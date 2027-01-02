//! **Refusing a file that parses and means nothing** — the constraints no shape can state.
//!
//! The reader (`from_toml`) answers one question: is this text TOML that spells this shape? A
//! file can pass that and still say something no run can mean — an inbreeding coefficient of 1.7, a length
//! spectrum whose shares sum to 1.4, a contamination table in which nobody was measured. **Owner's
//! decision of 2026-08-28**, because no step of the plan owned it. Spec §9's own sentence is about
//! the other half — "a **malformed** file fails at read **with a line number**, which is what using
//! an existing parser buys" — and neither clause fits here: these files are well formed, and this
//! walk has no line to give (below).
//!
//! # Where this runs, and why it is not the reader
//!
//! After parsing and before the projection back to `RunParameters`. It is deliberately **not**
//! folded into [`ParametersFile::from_toml`](super::ParametersFile::from_toml): that entry point
//! answers a question about the *text*, and a caller that wants to read a file and inspect it —
//! this module's own tests among them — should not have to satisfy the run's constraints to do so.
//!
//! **The projection back to `RunParameters` runs it first**: both
//! [`ParametersFile::to_run_parameters_for`](super::ParametersFile::to_run_parameters_for), the
//! entry point a run calls, and the projection it goes through call `validate` before reading a
//! row.
//!
//! # What it cannot give, and says so rather than pretending
//!
//! **No line number.** The reader's refusals come from a parser holding a byte span; these come from
//! walking a value that no longer remembers where it was written. What is given instead is **the
//! key's full path in the file's own spelling** — `inbreeding.by_sample[sample = "TS-1"]` — which a
//! reader can search for, and which survives the file being reformatted.
//!
//! **A line is available and was not taken.** The `toml` crate re-exports `serde_spanned::Spanned`,
//! so a field wrapped in `Spanned<T>` carries a byte range out of the parse this module's caller
//! already ran — no second pass. It was rejected because the wrapper would have to sit on the
//! *shape*, where it reaches `Serialize`, `PartialEq` and the round-trip equality the whole design
//! rests on (spec §1.2 goal 1), to improve a message on a file that is well formed. If the paths
//! below turn out not to be enough, that is the route.
//!
//! # Three kinds of refusal, and the third is the one that costs a day
//!
//! - **A value outside its documented range.** An inbreeding coefficient is a fraction in `[0, 1)`,
//!   a curve weight a share in `[0, 1]`, a substitution rate a probability. Also, for every float
//!   this walk reaches, a value that is not finite — which no range contains and which propagates
//!   silently through every score it touches.
//! - **A shape that is internally impossible.** An allele length variation with an even number of shares has
//!   no middle entry to be the reference length; one with fewer than three cannot express a slip in
//!   either direction; one whose shares do not sum to one is not a distribution.
//! - **A shape that says the opposite of what it means.** These are spec §5's states written
//!   longhand, and they are the expensive ones because they parse, project, and produce a plausible
//!   VCF. A contamination table in which no row was measured is an *uncontaminated run* written as
//!   a mixture with every fraction zero — the read likelihood then takes its mixture path instead
//!   of its plain one. A measurement missing either of its evidence counts is the in-memory *not
//!   measured* shape, which this file expresses by having no `measurement` key at all: it projects
//!   to the same value the absent key gives, so nothing downstream computes differently — what
//!   goes wrong is that the file claims a measurement, carries a `fitted_from_reads_of` true of
//!   nothing, and the run reports a lane as uncorrected while the file says it was measured.
//!
//! # And one refusal that is about this writer rather than about runs
//!
//! **An evidence count of exactly `i64::MAX` is the writer's saturation marker, not a
//! measurement.** TOML's integers are signed and 64-bit, so a `u64` count above `2^63 − 1` has no
//! representation; the writer saturates rather than emitting a number three different readers gave
//! three different answers to (measured when the writer was built). A count arriving back at exactly that value is therefore
//! either a saturated write or a number nobody could have counted — 9.2 quintillion reads — and
//! reading it as evidence would put a number the writer knows it lost into a run's report.

use super::to_toml::the_word_for_warrant;
use super::{
    BetweenLocusShare, ContaminationMeasurement, EvidenceCount, FORMAT_THAT_ADDED_THE_AUTOZYGOSITY,
    FORMAT_THAT_ADDED_THE_MISPLACEMENT, InformationalNumber, LevelSmoothing, MisreadAfterRunRow,
    MisreadBase, PairedNumber, ParametersFile, ParametersFileError, RepeatTracts, ShareSmoothing,
    StartOutcome, Warrant, WarrantedValue, between_locus_share_of, concentration_error_of,
};
use crate::calling::likelihood::ssr::DEFAULT_OUTLIER_WEIGHT;
use crate::misread_context::RunEntry;
use crate::parameter_estimation::joint::stratum_fits::{
    STATED_FLAT_CONCENTRATION, STATED_OWN_SHARES_CONCENTRATION,
};
use std::collections::{BTreeMap, BTreeSet};

/// How far an allele length variation's shares may sum from one and still be a distribution.
///
/// **Wide enough for the rounding a normalised vector carries, narrow enough to catch a hand
/// edit.** The miss is in the *summation*, not in the round trip: a float written by this writer
/// and read back is the same double, but a spectrum the fit normalised is a division followed by
/// an addition of many terms, and those do not land on one.
///
/// **Measured, over geometric spectra normalised to one:** 3, 5, 9 and 41 offsets summed to
/// exactly one; 21 offsets missed by 1.1e-16 and 101 offsets by 6.7e-16. So the worst seen is
/// about seven parts in ten quadrillion, and this tolerance is 1.5 million times that — while the
/// smallest edit a person would make to one share, a hundredth, is ten million times larger than
/// the tolerance. **Thirteen orders of magnitude separate the two**, and anything from about
/// 1e-14 to 1e-4 would divide them equally well; this is not a tuned number and nothing here
/// depends on its exact value.
const SHARES_MAY_MISS_ONE_BY: f64 = 1e-9;

/// The largest integer TOML can hold, which is what the writer saturates a `u64` count to.
const A_SATURATED_COUNT: u64 = i64::MAX as u64;

impl ParametersFile {
    /// **Refuse a file that parses and says something no run can mean.**
    ///
    /// Runs after [`from_toml`](Self::from_toml) and before the projection back to
    /// `RunParameters`. See this module's header for the three kinds of refusal and for why no
    /// line number is given.
    ///
    /// # Errors
    ///
    /// [`ParametersFileError::Meaningless`], naming the key's full path in the file's own
    /// spelling and what is wrong with it. The first failure stops the walk: a file with two bad
    /// values is reported one at a time, because a reader fixing them will re-run anyway and a
    /// list of every fault in a hand-edited file is mostly one fault's consequences.
    pub fn validate(&self) -> Result<(), ParametersFileError> {
        self.the_version_is_one_this_build_reads()?;
        self.the_identity_names_a_cohort()?;
        self.the_fits_starts_are_numbered_in_order()?;
        self.every_axis_covers_what_it_is_keyed_by()?;
        self.the_batching_puts_each_sample_in_one_batch()?;
        self.every_calibration_is_a_multiplier()?;
        self.contamination_is_absent_or_measured()?;
        self.every_inbreeding_coefficient_is_a_fraction()?;
        self.the_prior_seed_is_a_pair_of_concentrations()?;
        self.the_informational_tables_hold_numbers()?;
        self.the_tracts_left_out_hold_numbers()?;
        self.the_misread_table_holds_one_row_an_entry()?;
        self.the_snp_indel_fit_holds_numbers()?;
        self.the_repeat_tract_numbers_are_what_they_claim()?;
        self.every_read_group_has_a_stutter_multiplier()?;
        self.every_stated_constant_is_in_range()?;
        self.the_population_structure_is_shares_of_each_sample()?;
        self.the_autozygosity_section_is_not_older_than_its_format()?;
        self.the_misplacement_section_is_not_older_than_its_format()?;
        self.the_misplacement_rows_say_who_wrote_them()?;
        self.the_misplacement_numbers_are_in_range()?;
        Ok(())
    }

    /// **`[misread_after_runs]` is not in a file stamped before format 8**, which had no such
    /// table, and **a read group with rows has one for every entry of the table, and only those**
    /// (`str_context_error_fit.md` §5): a row naming a read group the file does not list or no
    /// entry of the table, an entry twice, an excess that is not a probability, a further-on row
    /// with an excess "as the run", or a read group with a gap is refused, naming the row.
    ///
    /// **These checks used to live in the projection alone**, so `estimate-parameters`, which
    /// checks the file it writes with `validate`, never ran them. Each excess also goes through
    /// the warrant rules every other warranted number does, with one difference: **a standard
    /// error of 0 is accepted here.** The fit writes one for every further-on `as_the_run`, where
    /// no read is counted and both rates are 0, so their binomial error is exactly 0; refusing it
    /// would refuse the fit's own output.
    fn the_misread_table_holds_one_row_an_entry(&self) -> Result<(), ParametersFileError> {
        use crate::misread_context::ENTRY_COUNT;
        let Some(misread) = &self.misread_after_runs else {
            return Ok(());
        };
        if self.format_version < FORMAT_THAT_ADDED_THE_MISREAD_TABLE {
            return Err(newer_than_the_files_format(
                "misread_after_runs",
                "table",
                FORMAT_THAT_ADDED_THE_MISREAD_TABLE,
                self.format_version,
            ));
        }
        let read_group_count = self.fitted_from.read_groups.len();
        let mut rows_of_each_group: BTreeMap<u32, [bool; ENTRY_COUNT]> = BTreeMap::new();
        for row in &misread.entries {
            let at = row.path();
            if row.read_group as usize >= read_group_count {
                return Err(refuse(
                    at,
                    format!("names a read group the run's {read_group_count} do not include"),
                ));
            }
            let entry = the_misread_entry_of(row).ok_or_else(|| {
                refuse(
                    at.clone(),
                    "is not an entry of the misread table: no entry has these run lengths and \
                     this base"
                        .to_string(),
                )
            })?;
            for (name, value) in [
                ("as_the_run", &row.as_the_run),
                ("other_wrong", &row.other_wrong),
            ] {
                let here = format!("{at}.{name}");
                if !(0.0..1.0).contains(&value.value) {
                    return Err(refuse(
                        here,
                        format!(
                            "is {}, and an excess misread rate is a probability below 1",
                            value.value
                        ),
                    ));
                }
                a_warranted_value(
                    &here,
                    &WarrantedValue {
                        standard_error: None,
                        ..*value
                    },
                    EvidenceCount::Reads(0),
                )?;
                if let Some(error) = value.standard_error {
                    a_misread_standard_error(&here, value.warrant, error)?;
                }
            }
            // **Further on, the whole excess is `other_wrong`**: scoring never reads `as_the_run`
            // there, so a value in it would look as if it applied and change nothing.
            if row.base == MisreadBase::FurtherOn && row.as_the_run.value != 0.0 {
                return Err(refuse(
                    format!("{at}.as_the_run"),
                    format!(
                        "is {}, but a base further on than the next has no favourite wrong base: \
                         its whole excess is `other_wrong`, and this must be 0",
                        row.as_the_run.value
                    ),
                ));
            }
            let seen = rows_of_each_group
                .entry(row.read_group)
                .or_insert([false; ENTRY_COUNT]);
            if std::mem::replace(&mut seen[entry.index()], true) {
                return Err(refuse(at, "is a second row for one entry".to_string()));
            }
        }
        for (group, seen) in rows_of_each_group {
            let missing = seen.iter().filter(|seen| !**seen).count();
            if missing > 0 {
                return Err(refuse(
                    format!("misread_after_runs.entries[read_group = {group}]"),
                    format!("lacks {missing} of the table's {ENTRY_COUNT} entries"),
                ));
            }
        }
        Ok(())
    }

    /// **`[snp_indel_fit]` holds numbers a fit can start from, and is not in a file stamped before
    /// format 10**, which had no such table: shares and excesses between 0 and 1, the two position
    /// shares together at most 1, error rates strictly between 0 and 1, positive shapes, and one
    /// row a read group the file lists and a sample. No calling run reads it, but a fit that starts
    /// from a rate of 0 or an excess above 1 scores a log of zero or panics on its first pass, and a
    /// doubled row would silently move the median a new sample starts from.
    fn the_snp_indel_fit_holds_numbers(&self) -> Result<(), ParametersFileError> {
        let Some(fit) = &self.snp_indel_fit else {
            return Ok(());
        };
        if self.format_version < FORMAT_THAT_ADDED_THE_SNP_INDEL_FIT {
            return Err(newer_than_the_files_format(
                "snp_indel_fit",
                "table",
                FORMAT_THAT_ADDED_THE_SNP_INDEL_FIT,
                self.format_version,
            ));
        }
        let at = "snp_indel_fit";
        let a_share: fn(f64) -> bool = |value| (0.0..=1.0).contains(&value);
        let a_rate = |value: f64| value > 0.0 && value < 1.0;
        let a_shape: fn(f64) -> bool = |value| value.is_finite() && value > 0.0;
        let (share, shape) = ((a_share, "a share"), (a_shape, "a positive number"));
        for (key, value, (holds, what)) in [
            ("mismapped_share", fit.mismapped_share, share),
            ("invariant_share", fit.invariant_share, share),
            (
                "fixed_non_reference_share",
                fit.fixed_non_reference_share,
                share,
            ),
            ("segregating_shape_a", fit.segregating_shape_a, shape),
            ("segregating_shape_b", fit.segregating_shape_b, shape),
        ] {
            if !holds(value) {
                return Err(refuse(
                    format!("{at}.{key}"),
                    format!("is {value}, which is not {what}"),
                ));
            }
        }
        if fit.invariant_share + fit.fixed_non_reference_share > 1.0 {
            return Err(refuse(
                format!("{at}.fixed_non_reference_share"),
                format!(
                    "is {}, which with invariant_share {} is more than every position",
                    fit.fixed_non_reference_share, fit.invariant_share
                ),
            ));
        }
        let listed: BTreeSet<u32> = self
            .fitted_from
            .read_groups
            .iter()
            .map(|row| row.read_group)
            .collect();
        let mut seen_groups = BTreeSet::new();
        for row in &fit.by_read_group {
            let field = format!("{at}.by_read_group[read_group = {}]", row.read_group);
            if !a_rate(row.ordinary_error_rate) || !a_rate(row.mismapped_error_rate) {
                return Err(refuse(field, "holds a rate that is not between 0 and 1"));
            }
            if !listed.contains(&row.read_group) {
                return Err(refuse(
                    field,
                    "names a read group `fitted_from.read_groups` does not list",
                ));
            }
            if !seen_groups.insert(row.read_group) {
                return Err(refuse(field, "is given twice"));
            }
        }
        let mut seen_samples = BTreeSet::new();
        for row in &fit.by_sample {
            // Quoted, as `inbreeding.by_sample` is: a sample name is free text, and unquoted a name
            // holding `]` or `, ` would read as the end of the key or a second one.
            let field = format!("{at}.by_sample[sample = {:?}]", row.sample);
            if !a_share(row.homozygote_excess) {
                return Err(refuse(
                    format!("{field}.homozygote_excess"),
                    format!("is {}, which is not between 0 and 1", row.homozygote_excess),
                ));
            }
            if !seen_samples.insert(row.sample.as_str()) {
                return Err(refuse(field, "is given twice"));
            }
        }
        Ok(())
    }

    /// **`[repeat_tracts_left_out]` holds finite numbers, and is not in a file stamped before format
    /// 7**, which had no such table — the same refusal [`Self::the_informational_tables_hold_numbers`]
    /// gives format 4's tables. Nothing else is checked: no run reads it.
    fn the_tracts_left_out_hold_numbers(&self) -> Result<(), ParametersFileError> {
        let Some(left_out) = &self.repeat_tracts_left_out else {
            return Ok(());
        };
        if self.format_version < FORMAT_THAT_ADDED_THE_TRACTS_LEFT_OUT {
            return Err(newer_than_the_files_format(
                "repeat_tracts_left_out",
                "table",
                FORMAT_THAT_ADDED_THE_TRACTS_LEFT_OUT,
                self.format_version,
            ));
        }
        let at = "repeat_tracts_left_out";
        if self.format_version < FORMAT_THAT_ADDED_THE_INTERRUPTED_COUNT
            && let Some(row) = left_out.by_stratum.iter().find(|row| row.interrupted > 0)
        {
            return Err(newer_than_the_files_format(
                format!(
                    "{at}.by_stratum[period = {}, reference_repeats = {}].interrupted",
                    row.period, row.reference_repeats
                ),
                "count",
                FORMAT_THAT_ADDED_THE_INTERRUPTED_COUNT,
                self.format_version,
            ));
        }
        if let Some(depth) = left_out.typical_depth {
            finite(format!("{at}.typical_depth"), depth)?;
        }
        if let Some(rule) = &left_out.depth_rule {
            finite(
                format!("{at}.depth_rule.times_expected"),
                rule.times_expected,
            )?;
            finite(format!("{at}.depth_rule.chance"), rule.chance)?;
        }
        if let Some(rule) = &left_out.stutter_tail_rule {
            finite(
                format!("{at}.stutter_tail_rule.times_rate"),
                rule.times_rate,
            )?;
            finite(format!("{at}.stutter_tail_rule.chance"), rule.chance)?;
        }
        Ok(())
    }

    /// **Each read group's stutter multipliers are finite positive numbers, one row a read group
    /// and motif length, and in a format-9 file every read group the file declares a slippage
    /// group for has one at every motif length it holds a fitted class of**
    /// (`str_library_stutter.md` §7).
    ///
    /// **Complete, because a missing row would be read as one**: calling scales a read group's
    /// class rates by its multiplier and takes one where the file has none, which is what an older
    /// file means and not what a format-9 file whose row was deleted means. A row for a read group
    /// with no slippage group, or a motif length with no fitted class, is a number no lookup
    /// reaches, refused as the other tables refuse a stray key.
    fn every_read_group_has_a_stutter_multiplier(&self) -> Result<(), ParametersFileError> {
        let at = "repeat_tracts.stutter_multiplier_by_read_group";
        let tracts = &self.repeat_tracts;
        let rows = &tracts.stutter_multiplier_by_read_group;
        if self.format_version < FORMAT_THAT_ADDED_THE_STUTTER_MULTIPLIERS {
            if rows.is_empty() {
                return Ok(());
            }
            return Err(newer_than_the_files_format(
                at,
                "table",
                FORMAT_THAT_ADDED_THE_STUTTER_MULTIPLIERS,
                self.format_version,
            ));
        }
        names_each_key_once(
            at,
            rows.iter()
                .map(|row| format!("read_group = {}, period = {}", row.read_group, row.period)),
        )?;
        for row in rows {
            let here = format!(
                "{at}[read_group = {}, period = {}].stutter_multiplier",
                row.read_group, row.period
            );
            a_warranted_value(&here, &row.stutter_multiplier, EvidenceCount::Reads(0))?;
            if row.stutter_multiplier.value <= 0.0 {
                return Err(refuse(
                    here,
                    format!(
                        "is {}, and a stutter multiplier scales a slip rate, so it is above zero; \
                         one is a read group of typical stutter",
                        row.stutter_multiplier.value
                    ),
                ));
            }
            if let Some(slipped) = row.slipped_reads {
                finite(
                    format!(
                        "{at}[read_group = {}, period = {}].slipped_reads",
                        row.read_group, row.period
                    ),
                    slipped,
                )?;
            }
        }
        let declared: BTreeSet<u32> = tracts
            .slippage_group_by_read_group
            .iter()
            .map(|row| row.read_group)
            .collect();
        let periods: BTreeSet<u8> = tracts
            .slippage_by_stratum_and_group
            .iter()
            .map(|row| row.period)
            .collect();
        let written: BTreeSet<(u32, u8)> = rows
            .iter()
            .map(|row| (row.read_group, row.period))
            .collect();
        for &read_group in &declared {
            for &period in &periods {
                if !written.contains(&(read_group, period)) {
                    return Err(refuse(
                        at,
                        format!(
                            "has no row for read group {read_group} at motif length {period}, and \
                             the file holds slip rates for that motif length; a missing row would \
                             be read as a multiplier of one. Write one, with warrant `supplied` if \
                             you set it yourself"
                        ),
                    ));
                }
            }
        }
        for &(read_group, period) in &written {
            if !declared.contains(&read_group) || !periods.contains(&period) {
                return Err(refuse(
                    format!("{at}[read_group = {read_group}, period = {period}]"),
                    "names a read group with no slippage group or a motif length with no slip \
                     rate, so no tract is ever scored with it; delete the row",
                ));
            }
        }
        Ok(())
    }

    /// **The two informational tables of format 4 hold numbers, and a marked number carries no
    /// error** (`parameter_prepass_joint_fit.md` §2.1.3): every value finite, every standard error
    /// a spread, and a number marked `separately_determined = false` refused if it carries a
    /// `standard_error`, since its curvature error describes where the trade and the bounds left it
    /// and not the population.
    ///
    /// **And neither table is in a file stamped before format 4**, which had neither: a file that
    /// says version 3 and holds one cannot say which format it was written in — the refusal the
    /// reader gives a format-3 key in a file stamped 1 or 2. Nothing else is checked: no run reads
    /// the tables.
    fn the_informational_tables_hold_numbers(&self) -> Result<(), ParametersFileError> {
        if self.format_version < FORMAT_THAT_ADDED_THE_INFORMATIONAL_TABLES {
            let tables = [
                (
                    "ordinary_site_prior.fitted_density",
                    self.ordinary_site_prior.fitted_density.is_some(),
                ),
                ("duplicated_positions", self.duplicated_positions.is_some()),
            ];
            if let Some((table, _)) = tables.into_iter().find(|(_, written)| *written) {
                return Err(newer_than_the_files_format(
                    table,
                    "table",
                    FORMAT_THAT_ADDED_THE_INFORMATIONAL_TABLES,
                    self.format_version,
                ));
            }
        }
        if let Some(density) = &self.ordinary_site_prior.fitted_density {
            let at = "ordinary_site_prior.fitted_density";
            finite(format!("{at}.stated_frequency"), density.stated_frequency)?;
            a_paired_number(&format!("{at}.invariant_share"), &density.invariant_share)?;
            an_informational_number(
                &format!("{at}.fixed_non_reference_share"),
                &density.fixed_non_reference_share,
            )?;
            a_paired_number(
                &format!("{at}.segregating_shape_a"),
                &density.segregating_shape_a,
            )?;
            an_informational_number(
                &format!("{at}.segregating_shape_b"),
                &density.segregating_shape_b,
            )?;
            an_informational_number(
                &format!("{at}.share_segregating_above_stated_frequency"),
                &density.share_segregating_above_stated_frequency,
            )?;
            an_informational_number(
                &format!("{at}.expected_heterozygosity"),
                &density.expected_heterozygosity,
            )?;
            an_informational_number(
                &format!("{at}.expected_alternative_frequency"),
                &density.expected_alternative_frequency,
            )?;
        }
        if let Some(duplicated) = &self.duplicated_positions {
            let at = "duplicated_positions";
            finite(
                format!("{at}.stated_frequency"),
                duplicated.stated_frequency,
            )?;
            a_paired_number(
                &format!("{at}.duplicated_share"),
                &duplicated.duplicated_share,
            )?;
            a_paired_number(
                &format!("{at}.carrier_shape_a"),
                &duplicated.carrier_shape_a,
            )?;
            an_informational_number(
                &format!("{at}.carrier_shape_b"),
                &duplicated.carrier_shape_b,
            )?;
            an_informational_number(
                &format!("{at}.share_with_carriers_above_stated_frequency"),
                &duplicated.share_with_carriers_above_stated_frequency,
            )?;
        }
        Ok(())
    }

    fn the_version_is_one_this_build_reads(&self) -> Result<(), ParametersFileError> {
        /// **Format 12, the first written after base-quality recalibration**: a file of an earlier
        /// format carries a multiplier fitted to cover errors each read group's table now charges
        /// (`super::FORMAT_VERSION`'s documentation). Formats 1 and 2 were written only by the
        /// repeat-tract fit deleted on 2026-10-16.
        const OLDEST_FORMAT_THIS_BUILD_READS: u32 = 12;
        // **Both a past and a future version are refused**, which is the shape the project's other
        // TOML artefact already uses (`SampleSummaryError::UnsupportedVersion`). A version this
        // build knows passes. Versions 1 and 2 were written only by the repeat-tract fit deleted
        // on 2026-10-16, and the reader refuses a file saying either before it parses the shape
        // (`ParametersFile::from_toml`), so a file read from text reaches this check saying 1 or 2
        // only if it was built in memory.
        if self.format_version < OLDEST_FORMAT_THIS_BUILD_READS {
            return Err(refuse(
                "format_version",
                format!(
                    "is {}, from before base-quality recalibration: its error-probability \
                     multipliers would be applied on top of each read group's recalibration table \
                     and count the same errors twice. Write the parameters again with this build \
                     (version {})",
                    self.format_version,
                    super::FORMAT_VERSION
                ),
            ));
        }
        if self.format_version > super::FORMAT_VERSION {
            return Err(refuse(
                "format_version",
                format!(
                    "is {}, and this build reads versions {OLDEST_FORMAT_THIS_BUILD_READS} to {}; a higher number means the file was written by a newer build of this caller, so run that build or refit",
                    self.format_version,
                    super::FORMAT_VERSION
                ),
            ));
        }
        Ok(())
    }

    /// **The SNP/indel fit's starts are numbered from one in the order they ran, and a start that
    /// agreed names an earlier one** — the only start it could have agreed with.
    fn the_fits_starts_are_numbered_in_order(&self) -> Result<(), ParametersFileError> {
        let Some(starts) = &self.fitted_from.snp_indel_fit_starts else {
            return Ok(());
        };
        if starts.is_empty() {
            return Err(refuse(
                "fitted_from.snp_indel_fit_starts",
                "is empty, and a fit runs from at least one start; delete the key where no fit stands \
                 behind the file",
            ));
        }
        for (index, start) in starts.iter().enumerate() {
            let at = format!("fitted_from.snp_indel_fit_starts[{index}]");
            let expected = u32::try_from(index + 1).unwrap_or(u32::MAX);
            if start.start != expected {
                return Err(refuse(
                    format!("{at}.start"),
                    format!(
                        "is {}, and the starts are numbered from one in the order the fit ran \
                         them, so this one is {expected}",
                        start.start
                    ),
                ));
            }
            match (start.ended, start.agreed_with_start) {
                (StartOutcome::AgreedWithAnEarlierStart, Some(earlier)) => {
                    // **Only a start that converged can be agreed with**: what a later start is
                    // judged against is an earlier start's converged answer.
                    let converged = earlier >= 1
                        && earlier < start.start
                        && starts[earlier as usize - 1].ended == StartOutcome::Converged;
                    if !converged {
                        return Err(refuse(
                            format!("{at}.agreed_with_start"),
                            format!(
                                "is {earlier}, and a start can only agree with an earlier start \
                                 that converged; name one numbered below {} whose `ended` is \
                                 `converged`",
                                start.start
                            ),
                        ));
                    }
                }
                (StartOutcome::AgreedWithAnEarlierStart, None) => {
                    return Err(refuse(
                        format!("{at}.agreed_with_start"),
                        "is missing, and a start that agreed says which earlier start it agreed \
                         with; write that start's number",
                    ));
                }
                (_, Some(_)) => {
                    return Err(refuse(
                        format!("{at}.agreed_with_start"),
                        "is written beside a start that did not agree with an earlier one; delete \
                         it, or set `ended` to `agreed_with_an_earlier_start`",
                    ));
                }
                (_, None) => {}
            }
        }
        Ok(())
    }

    fn the_identity_names_a_cohort(&self) -> Result<(), ParametersFileError> {
        if self.ploidy == 0 {
            return Err(refuse("ploidy", "is 0, and a run calls at least one copy"));
        }
        if self.fitted_from.samples.is_empty() {
            return Err(refuse(
                "fitted_from.samples",
                "is empty, and every per-sample number in the file is keyed by a name in it",
            ));
        }
        if self.fitted_from.read_groups.is_empty() {
            return Err(refuse(
                "fitted_from.read_groups",
                "is empty, and every read of a run belongs to a read group",
            ));
        }

        // **The axis has to be dense over `0..n`.** `RunParameters` indexes calibration and
        // contamination by read-group id, so a gap drops the highest read group entirely and
        // surfaces as a panic at whichever locus first carries one of that library's reads
        // (`run_parameters.rs`, module documentation). Checked here so the message is about the
        // file. **Whether these ids are the *run's* ids is a different question** — that is one of
        // spec §6's bindings and belongs to `refuse_if_not_this_runs_inputs`; this only asks whether the file is coherent
        // with itself.
        let mut seen: Vec<u32> = self
            .fitted_from
            .read_groups
            .iter()
            .map(|row| row.read_group)
            .collect();
        seen.sort_unstable();
        for (expected, found) in seen.iter().enumerate() {
            if *found as usize != expected {
                return Err(refuse(
                    "fitted_from.read_groups",
                    format!(
                        "has no read group {expected}: it names {}, and a run's read groups are \
                         numbered from zero with none missing. A gap silently drops the highest \
                         read group",
                        a_list_of(&seen)
                    ),
                ));
            }
        }

        // **`fitted_from.samples` is the read-group table's own first-seen sample order, exactly
        // once each.** Two separate failures, and both are silent.
        //
        // A **repeat** in the list gives two per-sample rows the same index: the projection
        // resolves both to the first slot and the second sample's coefficient and batch never
        // land anywhere, so a run scores one plant's reads under another's inbreeding.
        //
        // A **different order** is worse, because nothing anywhere would notice. The projection
        // reads the per-sample tables by *name* into this list and hands calling a vector indexed
        // by its position, while the writer writes them in the run's own sample order, which is
        // the read-group table's first-seen order. A file whose two orders disagree validates,
        // projects, and gives every sample its neighbour's inbreeding coefficient and batch.
        //
        // **This is the file's agreement with itself, not with the run** — whether these are the
        // *run's* samples is spec §6's second binding, checked by
        // `refuse_if_not_this_runs_inputs`.
        let mut first_seen: Vec<&str> = Vec::with_capacity(self.fitted_from.samples.len());
        for row in &self.fitted_from.read_groups {
            if !first_seen.contains(&row.sample.as_str()) {
                first_seen.push(row.sample.as_str());
            }
        }
        if first_seen != self.fitted_from.samples {
            let odd = first_seen
                .iter()
                .zip(&self.fitted_from.samples)
                .position(|(from_the_table, listed)| from_the_table != listed);
            return Err(refuse(
                "fitted_from.samples",
                match odd {
                    Some(at) => format!(
                        "names {:?} in position {at} where the read-group table's samples, in the \
                         order they first appear, have {:?}; every per-sample row is read by name \
                         into this list and handed to the run as a position, so a list in another \
                         order gives each sample its neighbour's numbers",
                        self.fitted_from.samples[at], first_seen[at]
                    ),
                    None => format!(
                        "holds {} names and the read-group table names {} distinct samples; the \
                         list is that table's samples, in the order they first appear, once each",
                        self.fitted_from.samples.len(),
                        first_seen.len()
                    ),
                },
            ));
        }
        Ok(())
    }

    /// **Every table keyed by the read-group axis covers it, and every per-sample table names
    /// samples the file declares.**
    ///
    /// The check above says the *declaration* runs `0..n`; this says the four tables written
    /// against that declaration agree with it. **The gap between the two is a hand edit**, which is
    /// the only way such a file arises — this writer builds all four from the dense vector itself.
    ///
    /// **And its symptom is spec §5's third row with no message.** The projection builds its
    /// vectors over `0..count` by *keyed lookup*, so a deleted calibration row does not shift the
    /// others: the missing id's slot becomes `ReadGroupCalibration::defaulted` — scale one, warrant
    /// `Defaulted`. The file's claim that this library was fitted disappears, the run reports it as
    /// a library nothing could be fitted for, and nothing anywhere says a row went missing.
    ///
    /// **A duplicate is refused for the same reason**: two rows for one read group means a keyed
    /// lookup discards one of them, and which one is an accident of order.
    fn every_axis_covers_what_it_is_keyed_by(&self) -> Result<(), ParametersFileError> {
        let read_groups = self.fitted_from.read_groups.len();
        covers_the_read_groups(
            "base_quality_calibration.by_read_group",
            self.base_quality_calibration
                .by_read_group
                .iter()
                .map(|row| row.read_group),
            read_groups,
        )?;
        if let Some(table) = &self.contamination {
            covers_the_read_groups(
                "contamination.by_read_group",
                table.by_read_group.iter().map(|row| row.read_group),
                read_groups,
            )?;
        }
        covers_the_read_groups(
            "sequencing_batches.by_read_group",
            self.sequencing_batches
                .by_read_group
                .iter()
                .map(|row| row.read_group),
            read_groups,
        )?;
        // **This one names read groups rather than covering them**, and that is the writer's
        // own rule: it writes a row only for a read group the run declared a slippage group for
        // (`from_run_parameters`'s `repeat_tracts_of`), because a read group the declaration does
        // not name has no slippage group — `StratumFits::at` answers `UnknownReadGroup` for it and
        // no slippage number is ever looked up under it. **A run with no repeat tracts at all
        // declares none**, which is the defaults run (no fit, no supplied file) and the single-sample case
        // `CLAUDE.md` puts first; requiring density here refused a file this caller had just
        // written.
        names_only_the_read_groups(
            "repeat_tracts.slippage_group_by_read_group",
            self.repeat_tracts
                .slippage_group_by_read_group
                .iter()
                .map(|row| row.read_group),
            read_groups,
        )?;
        // **The substitution rate is keyed by a read group too, and is likewise sparse** — a row
        // exists only where a rate was fitted for that `(read group × stratum × ploidy)`. What it
        // may not do is name a read group the identity block does not list, which is the mirror
        // of the gap refused above: the projection keys the map by that id, so a stray one is a
        // rate no locus can ever read.
        names_only_the_read_groups(
            "repeat_tracts.substitution_rate_by_stratum",
            self.repeat_tracts
                .substitution_rate_by_stratum
                .iter()
                .map(|row| row.read_group),
            read_groups,
        )?;
        self.no_repeat_tract_table_names_one_thing_twice()?;
        self.every_group_number_is_below_the_read_group_count()?;
        names_the_samples(
            "inbreeding.by_sample",
            self.inbreeding
                .by_sample
                .iter()
                .map(|row| row.sample.as_str()),
            &self.fitted_from.samples,
        )?;
        names_the_samples(
            "sequencing_batches.by_sample",
            self.sequencing_batches
                .by_sample
                .iter()
                .map(|row| row.sample.as_str()),
            &self.fitted_from.samples,
        )
    }

    /// **Every slippage group and every batch is numbered below the file's read-group count.**
    ///
    /// Both are numbered from 0 and each holds at least one read group, so a number at or above
    /// the count is one no run could have written. **And the number sizes a table**: the
    /// projection makes every stratum as wide as the highest slippage group, and the calling loop
    /// as wide as the highest batch, so `slippage_group = 4000000000` asked for a table of four
    /// billion slots and the run was killed for memory rather than told what was wrong (found by
    /// fuzzing, 2026-10-31).
    fn every_group_number_is_below_the_read_group_count(&self) -> Result<(), ParametersFileError> {
        let read_groups = self.fitted_from.read_groups.len();
        let tracts = &self.repeat_tracts;
        let numbered = [
            (
                "repeat_tracts.slippage_group_by_read_group",
                "slippage_group",
                tracts
                    .slippage_group_by_read_group
                    .iter()
                    .map(|row| row.slippage_group)
                    .max(),
            ),
            (
                "repeat_tracts.slippage_by_stratum_and_group",
                "slippage_group",
                tracts
                    .slippage_by_stratum_and_group
                    .iter()
                    .map(|row| row.slippage_group)
                    .max(),
            ),
            (
                "sequencing_batches.by_read_group",
                "batch",
                self.sequencing_batches
                    .by_read_group
                    .iter()
                    .map(|row| row.batch)
                    .max(),
            ),
            (
                "sequencing_batches.by_sample",
                "batch",
                self.sequencing_batches
                    .by_sample
                    .iter()
                    .map(|row| row.batch)
                    .max(),
            ),
        ];
        for (at, field, highest) in numbered {
            if let Some(highest) = highest
                && highest as usize >= read_groups
            {
                return Err(refuse(
                    at.to_string(),
                    format!(
                        "names {field} {highest}, and the file lists {read_groups} read group(s); \
                         every {field} holds at least one read group and they are numbered from \
                         0, so none can be {read_groups} or more"
                    ),
                ));
            }
        }
        Ok(())
    }

    /// **No repeat-tract table names one thing twice.**
    ///
    /// **A duplicate here is silent in a way a gap is not.** Each of these four tables becomes a
    /// map keyed by the row's own fields, so a second row for one key overwrites the first and
    /// nothing says which of the two the run scored under — the order the rows happen to sit in
    /// decides it. `StratumFits::over`, which builds the same map from the *fit's* outcomes,
    /// carries a release-level assert against exactly this, on the stated grounds that "the two
    /// levels can differ by a factor of five".
    ///
    /// **And this is the input path where it is plausible.** The fit cannot produce a duplicate;
    /// a person copying a `slippage_by_stratum_and_group` row to edit it and forgetting to change
    /// the stratum can. The refusal names the key, which the projection could not.
    fn no_repeat_tract_table_names_one_thing_twice(&self) -> Result<(), ParametersFileError> {
        let tracts = &self.repeat_tracts;
        names_each_key_once(
            "repeat_tracts.slippage_group_by_read_group",
            tracts
                .slippage_group_by_read_group
                .iter()
                .map(|row| format!("read_group = {}", row.read_group)),
        )?;
        names_each_key_once(
            "repeat_tracts.slippage_by_stratum_and_group",
            tracts.slippage_by_stratum_and_group.iter().map(|row| {
                format!(
                    "period = {}, reference_repeats = {}, slippage_group = {}",
                    row.period, row.reference_repeats, row.slippage_group
                )
            }),
        )?;
        names_each_key_once(
            "repeat_tracts.allele_length_variation_by_stratum",
            tracts.allele_length_variation_by_stratum.iter().map(|row| {
                format!(
                    "period = {}, reference_repeats = {}",
                    row.period, row.reference_repeats
                )
            }),
        )?;
        names_each_key_once(
            "repeat_tracts.allele_length_variation_by_period",
            tracts
                .allele_length_variation_by_period
                .iter()
                .map(|row| format!("period = {}", row.period)),
        )?;
        names_each_key_once(
            "repeat_tracts.substitution_rate_by_stratum",
            tracts.substitution_rate_by_stratum.iter().map(|row| {
                format!(
                    "read_group = {}, period = {}, reference_repeats = {}, ploidy = {}",
                    row.read_group, row.period, row.reference_repeats, row.ploidy
                )
            }),
        )
    }

    /// **A sample's libraries all ran in one batch, and it is the batch its own row names.**
    ///
    /// The batch is the population a contaminating read is drawn from (spec §3.4), and the file
    /// writes it twice — once a read group and once a sample — because the mixture reads both
    /// axes. **The two can disagree in a file and cannot in memory**:
    /// `SequencingBatches::declared` refuses a declaration in which one sample's libraries ran in
    /// two batches, naming the sample, so a file saying that is one no run could have produced
    /// and one the projection could not carry.
    ///
    /// **Its symptom is not a crash but a wrong neighbour.** A sample whose row says batch 0
    /// while its second library's row says batch 1 has its contaminant genotype drawn against one
    /// batch's frequencies and that library's reads scored against another's — two different
    /// populations, both plausible, in one sample.
    fn the_batching_puts_each_sample_in_one_batch(&self) -> Result<(), ParametersFileError> {
        let batch_of_read_group: BTreeMap<u32, u32> = self
            .sequencing_batches
            .by_read_group
            .iter()
            .map(|row| (row.read_group, row.batch))
            .collect();
        let batch_of_sample: BTreeMap<&str, u32> = self
            .sequencing_batches
            .by_sample
            .iter()
            .map(|row| (row.sample.as_str(), row.batch))
            .collect();
        for row in &self.fitted_from.read_groups {
            // **Both lookups are total** by the time this runs, and each rests on a check above:
            // the read-group one on the axis check, which refuses a batch table that does not
            // cover `0..n` once each, and the sample one on the identity check, which refuses a
            // sample list that is not the read-group table's own samples in first-seen order. The
            // second was not true until 2026-08-30, and a read-group row naming a sample the list
            // did not hold — a typo — slipped past this whole comparison. So it refuses rather
            // than skipping, and says which of the two is missing.
            let (Some(&of_read_group), Some(&of_sample)) = (
                batch_of_read_group.get(&row.read_group),
                batch_of_sample.get(row.sample.as_str()),
            ) else {
                return Err(refuse(
                    "sequencing_batches",
                    format!(
                        "does not batch read group {} and its sample {:?}: one of the two has no \
                         row, so nothing says which population that library's contaminating reads \
                         are drawn from",
                        row.read_group, row.sample
                    ),
                ));
            };
            if of_read_group != of_sample {
                return Err(refuse(
                    format!(
                        "sequencing_batches.by_read_group[read_group = {}]",
                        row.read_group
                    ),
                    format!(
                        "puts read group {} in batch {of_read_group} and \
                         `sequencing_batches.by_sample` puts its sample {:?} in batch \
                         {of_sample}; a sample's libraries all ran in one batch, because the \
                         batch is the population a contaminating read is drawn from and a sample \
                         has one",
                        row.read_group, row.sample
                    ),
                ));
            }
        }
        Ok(())
    }

    fn every_calibration_is_a_multiplier(&self) -> Result<(), ParametersFileError> {
        for row in &self.base_quality_calibration.by_read_group {
            let at = format!(
                "base_quality_calibration.by_read_group[read_group = {}].error_probability_multiplier",
                row.read_group
            );
            a_warranted_value(
                &at,
                &row.error_probability_multiplier,
                EvidenceCount::Reads(0),
            )?;
            // **Strictly above zero, and no upper bound.** A zero multiplies every read's error
            // probability to nothing, which charges the whole library the error floor — maximal
            // confidence about every base, from a number that says the fit found no errors at all;
            // `ReadGroupCalibration::from_fitted_rate` refuses it on the way in for that reason.
            // Above one is legitimate and common: it says the instrument was optimistic.
            if row.error_probability_multiplier.value <= 0.0 {
                return Err(refuse(
                    at,
                    format!(
                        "is {:?}, and a multiplier on an error probability is above zero — a zero \
                         charges every read of that read group the error floor",
                        row.error_probability_multiplier.value
                    ),
                ));
            }
            // **A `recalibrated` multiplier is 1 by definition**: the reads were already charged their
            // read group's table, and the warrant says the multiplier adds nothing to it
            // (`base_quality_recalibration.md` §3.4). A different value under it is an edit that
            // forgot to say `supplied`.
            if row.error_probability_multiplier.warrant == Warrant::Recalibrated
                && row.error_probability_multiplier.value != 1.0
            {
                return Err(refuse(
                    at,
                    format!(
                        "is {:?} under `recalibrated`, which is always 1; mark it `supplied` to \
                         apply another multiplier on top of the recalibration",
                        row.error_probability_multiplier.value
                    ),
                ));
            }
            // **⚑ Every warrant is free on this key, `defaulted` included — and it is the one
            // key of the file's three defaultable numbers where that is so.** A rung was once
            // added here reading *`defaulted` implies
            // [`DEFAULT_ERROR_PROBABILITY_MULTIPLIER`], as the outlier weight and the tract
            // ladder's fallback concentration already do*, and it **refused a file this caller
            // had just written**. It is recorded rather than left out, so that the next reader
            // of `doc/devel/ng/spec/parameters_file.md` §5's third row does not add it again.
            //
            // **The two rules are not the same rule.** On the outlier weight and the fallback
            // concentration, `defaulted` means *the run took this compiled-in number*, so the
            // value is determined by the warrant. Here it means something one level up: the
            // multiplier is a fitted error **rate** divided by the geometric mean of that read
            // group's minted error, and
            // [`from_fitted_rate`](crate::calling::likelihood::ReadGroupCalibration::from_fitted_rate)
            // copies **the rate's** warrant onto the ratio. The pre-pass's error-rate ladder has
            // a `Defaulted` bottom rung of its own —
            // [`DEFAULT_ERROR_RATE`](crate::parameter_estimation::DEFAULT_ERROR_RATE)
            // at 0.001, taken by a read group with too few sites to fit, no sibling to borrow
            // from and nothing supplied — so a legitimate run produces a `defaulted` multiplier
            // of `0.001 / that library's mean minted error`, which is one only by coincidence.
            // Measured, in `from_run_parameters`'s
            // `a_run_whose_rates_were_defaulted_writes_a_file_its_own_reader_accepts`: two
            // libraries whose reads averaged an error of 2.5e-4 and 5e-4 write 4.0 and 2.0.
            //
            // **RULED (owner, 2026-08-31): that is what a run should do.** A library's real error
            // rate is never its reported sequencing quality, because the qualities describe base
            // calling while the reads also carry mismapping, chimeras and damage. So a read group
            // the fit could not measure is charged a stated rate rather than taken at its word,
            // and the multiplier is above one on any real library. Recorded in
            // `PROJECT_STATUS.md`. Spec §5's third row said *"scale 1.0, warrant `Defaulted`"*
            // until it was corrected on 2026-10-22.
            //
            // **The run that fitted nothing has no such multiplier**, because it has no mean
            // reported error to divide by; it takes
            // [`DEFAULT_ERROR_PROBABILITY_MULTIPLIER`](crate::calling::likelihood::DEFAULT_ERROR_PROBABILITY_MULTIPLIER),
            // 2.0 since 2026-10-22, and that too is `defaulted`. So the value of a `defaulted`
            // multiplier is not fixed by either rule, and this check stays absent.
        }
        Ok(())
    }

    fn contamination_is_absent_or_measured(&self) -> Result<(), ParametersFileError> {
        let Some(table) = &self.contamination else {
            // **Absence is the uncontaminated run**, and it is a real model state rather than a
            // gap (spec §3.4). Nothing to check.
            return Ok(());
        };
        if table.by_read_group.is_empty() {
            return Err(refuse(
                "contamination.by_read_group",
                "is empty; an uncontaminated run has no [contamination] section at all, and an \
                 empty table says the section was written and then emptied",
            ));
        }
        if table
            .by_read_group
            .iter()
            .all(|row| row.measurement.is_none())
        {
            return Err(refuse(
                "contamination",
                "has a row for every read group and a measurement for none of them, which is the \
                 uncontaminated run written longhand; leave the section out instead, because a \
                 table of unmeasured rows takes the read likelihood's mixture path with every \
                 fraction zero where absence takes its plain one",
            ));
        }
        for row in &table.by_read_group {
            let Some(measurement) = &row.measurement else {
                continue;
            };
            let at = format!(
                "contamination.by_read_group[read_group = {}].measurement",
                row.read_group
            );
            // **Half-open at one, which is where the consumer's own bound is.**
            // `FrozenContamination::new` asserts `(0.0..1.0)` and says why: "a whole library of
            // another individual's DNA is not a sample of this one". A share of exactly one
            // accepted here becomes a panic several frames later, naming a read group rather than
            // a file — which is the failure this whole module exists to move earlier.
            let share_at = format!("{at}.share_of_reads_from_another_sample");
            finite(
                share_at.clone(),
                measurement.share_of_reads_from_another_sample,
            )?;
            if !(0.0..1.0).contains(&measurement.share_of_reads_from_another_sample) {
                return Err(refuse(
                    share_at,
                    format!(
                        "is {}, and a share of a lane's reads that came from somebody else is at \
                         or above zero and below one — a whole library of another individual is \
                         not a sample of this one",
                        measurement.share_of_reads_from_another_sample
                    ),
                ));
            }
            no_count_is_a_saturation(&at, measurement)?;
            // **Either count zero is the in-memory *not measured* shape**, and it is *either*
            // rather than *both* because that is what the predicate says:
            // `ContaminationView::was_measured` is `markers_with_reads > 0 && reads_on_markers >
            // 0` (`likelihood/mod.rs`), so its negation is a disjunction. A row with markers zero
            // and 90,233 reads is the worse of the two — it says *measured, 3.1%* in the file and
            // reads back in memory as never measured at all.
            //
            // **What such a row projects to is `UNMEASURED_READ_GROUP`**, the same value the
            // absent key gives, so nothing downstream computes differently; what goes wrong is
            // upstream of that. The file asserts a measurement, carries a
            // `fitted_from_reads_of` that is true of nothing, and the run reports a library as
            // uncorrected while the file says it was measured.
            if measurement.markers_with_reads == 0 || measurement.reads_on_markers == 0 {
                return Err(refuse(
                    at,
                    format!(
                        "says it was measured and carries the evidence of not being measured — \
                         markers_with_reads {} and reads_on_markers {}, where a measurement needs \
                         both above zero. Delete the whole `measurement` key instead: that is how \
                         this file says a lane could not be measured, and it is what this row \
                         already means to whatever reads it",
                        measurement.markers_with_reads, measurement.reads_on_markers
                    ),
                ));
            }
        }
        Ok(())
    }

    /// **`[population_structure]` is not in a file stamped before format 11**, and it says one of
    /// two things: `groups = 1` with no rows, or two or more groups with one row for every sample
    /// of the run, each holding one share a group, each share a fraction, summing to one, and
    /// one F_ST a pair of groups, each a fraction.
    /// **`[autozygosity]` is not in a file stamped before format 13**, which had no such section
    /// (`local_autozygosity.md` §4.3). Calling does not read it, so nothing else is checked here.
    fn the_autozygosity_section_is_not_older_than_its_format(
        &self,
    ) -> Result<(), ParametersFileError> {
        if self.autozygosity.is_some() && self.format_version < FORMAT_THAT_ADDED_THE_AUTOZYGOSITY {
            return Err(newer_than_the_files_format(
                "autozygosity",
                "section",
                FORMAT_THAT_ADDED_THE_AUTOZYGOSITY,
                self.format_version,
            ));
        }
        Ok(())
    }

    /// **`[misplacement]` is not in a file stamped before format 14**, which had no such section
    /// (`read_stray.md` §6).
    fn the_misplacement_section_is_not_older_than_its_format(
        &self,
    ) -> Result<(), ParametersFileError> {
        if self.misplacement.is_some() && self.format_version < FORMAT_THAT_ADDED_THE_MISPLACEMENT {
            return Err(newer_than_the_files_format(
                "misplacement",
                "section",
                FORMAT_THAT_ADDED_THE_MISPLACEMENT,
                self.format_version,
            ));
        }
        Ok(())
    }

    /// **Each `[misplacement]` row says who wrote it, and holds what that command writes**
    /// (`read_stray_floor_in_census.md` §4.4): `fitted_by` is `estimate_parameters` or
    /// `first_pass`; an `estimate_parameters` row is in a file of format 15 or later, was fitted
    /// from its own reads or found no floor, and carries `E[1 − p]` (above 0, at most 1) with its
    /// position count; a `first_pass` row carries neither; and no read group has two rows.
    ///
    /// **From format 15, a `first_pass` row is a shallow sample's** (plan §5.2): it never says
    /// `own_reads` and never holds a foreign share, because the deep samples' tables and shares
    /// are fitted by `estimate-parameters`. A format-14 file, whose first pass fitted every sample,
    /// keeps both.
    fn the_misplacement_rows_say_who_wrote_them(&self) -> Result<(), ParametersFileError> {
        use super::{FITTED_BY_ESTIMATE_PARAMETERS, FITTED_BY_FIRST_PASS};
        let Some(section) = &self.misplacement else {
            return Ok(());
        };
        let mut seen = std::collections::BTreeSet::new();
        for (at, row) in section.read_groups.iter().enumerate() {
            let field = |key: &str| format!("misplacement.read_groups[{at}].{key}");
            if !seen.insert((row.sample.as_str(), row.read_group)) {
                return Err(refuse(
                    format!("misplacement.read_groups[{at}]"),
                    format!(
                        "is a second row for read group {} of sample {}; a read group has one row",
                        row.read_group, row.sample
                    ),
                ));
            }
            match row.fitted_by.as_str() {
                FITTED_BY_ESTIMATE_PARAMETERS => {
                    if self.format_version < super::FORMAT_THAT_ADDED_ESTIMATE_PARAMETERS_ROWS {
                        return Err(newer_than_the_files_format(
                            field("fitted_by"),
                            "value `estimate_parameters`",
                            super::FORMAT_THAT_ADDED_ESTIMATE_PARAMETERS_ROWS,
                            self.format_version,
                        ));
                    }
                    if !matches!(
                        row.fitted_from.as_str(),
                        "own_reads" | "no_floor" | super::FLOOR_NOT_CREDIBLE
                    ) {
                        return Err(refuse(
                            field("fitted_from"),
                            format!(
                                "is `{}` on a row estimate-parameters wrote, which fits a read \
                                 group from its own reads (`own_reads`), finds no floor \
                                 (`no_floor`) or does not use the one it found (`{}`)",
                                row.fitted_from,
                                super::FLOOR_NOT_CREDIBLE
                            ),
                        ));
                    }
                    if row.fitted_from == super::FLOOR_NOT_CREDIBLE
                        && (row.floor.is_some() || row.foreign_share.is_some())
                    {
                        return Err(refuse(
                            field("fitted_from"),
                            format!(
                                "is `{}` on a row that holds a floor or a foreign share, which \
                                 such a row leaves out",
                                super::FLOOR_NOT_CREDIBLE
                            ),
                        ));
                    }
                    match row.expected_reference_in_foreign {
                        Some(expected) if expected > 0.0 && expected <= 1.0 => {}
                        Some(expected) => {
                            return Err(refuse(
                                field("expected_reference_in_foreign"),
                                format!("is {expected}, and a probability above 0 is wanted"),
                            ));
                        }
                        None => {
                            return Err(refuse(
                                field("expected_reference_in_foreign"),
                                "is missing, and a row estimate-parameters wrote carries it",
                            ));
                        }
                    }
                    if row.reference_in_foreign_positions.is_none() {
                        return Err(refuse(
                            field("reference_in_foreign_positions"),
                            "is missing, and a row estimate-parameters wrote carries it",
                        ));
                    }
                }
                FITTED_BY_FIRST_PASS => {
                    if self.format_version >= super::FORMAT_THAT_ADDED_ESTIMATE_PARAMETERS_ROWS {
                        if row.fitted_from == "own_reads" {
                            return Err(refuse(
                                field("fitted_from"),
                                "is `own_reads` on a row the first pass wrote; from format 15 a \
                                 sample's own reads are fitted by estimate-parameters",
                            ));
                        }
                        if row.foreign_share.is_some() {
                            return Err(refuse(
                                field("foreign_share"),
                                "is on a row the first pass wrote; from format 15 a foreign share \
                                 is fitted by estimate-parameters, for deep samples only",
                            ));
                        }
                    }
                    for (key, present) in [
                        (
                            "expected_reference_in_foreign",
                            row.expected_reference_in_foreign.is_some(),
                        ),
                        (
                            "reference_in_foreign_positions",
                            row.reference_in_foreign_positions.is_some(),
                        ),
                    ] {
                        if present {
                            return Err(refuse(
                                field(key),
                                "is on a row the first pass wrote, which only estimate-parameters \
                                 rows carry",
                            ));
                        }
                    }
                }
                other => {
                    return Err(refuse(
                        field("fitted_by"),
                        format!("is `{other}`, and is `estimate_parameters` or `first_pass`"),
                    ));
                }
            }
        }
        Ok(())
    }

    /// **Each number of `[misplacement]` is a number in its range**: a floor and a class's chance
    /// are probabilities, a foreign share is at most one half (the cap
    /// [`foreign_share`](crate::parameter_estimation::misplacement_table::foreign_share) applies
    /// and calling's reader asks for), and a class's reads are a count.
    ///
    /// **Checked here, though calling's reader checks the chance and the share again**, for two
    /// reasons. This is the check `estimate-parameters` runs on a file before it writes it, and
    /// the section's writer spells a float as Rust does: a `NaN` comes out as `NaN`, which TOML
    /// does not read, so a fit that produced one would leave a file no run can open, after
    /// passing every check. And calling never reads the floor's value or a class's reads, so
    /// nothing else would notice a wrong one.
    fn the_misplacement_numbers_are_in_range(&self) -> Result<(), ParametersFileError> {
        let Some(section) = &self.misplacement else {
            return Ok(());
        };
        for (at, row) in section.read_groups.iter().enumerate() {
            if let Some(floor) = row.floor {
                a_share(&format!("misplacement.read_groups[{at}].floor"), floor)?;
            }
            if let Some(share) = row.foreign_share {
                let field = format!("misplacement.read_groups[{at}].foreign_share");
                finite(field.clone(), share)?;
                if !(0.0..=0.5).contains(&share) {
                    return Err(refuse(
                        field,
                        format!(
                            "is {share}, and a read group's share of reads from another \
                             individual is in [0, 0.5]"
                        ),
                    ));
                }
            }
        }
        for (at, class) in section.classes.iter().enumerate() {
            a_share(&format!("misplacement.classes[{at}].chance"), class.chance)?;
            let field = format!("misplacement.classes[{at}].reads");
            finite(field.clone(), class.reads)?;
            if class.reads < 0.0 {
                return Err(refuse(
                    field,
                    format!("is {}, and a count of reads is not negative", class.reads),
                ));
            }
        }
        Ok(())
    }

    fn the_population_structure_is_shares_of_each_sample(&self) -> Result<(), ParametersFileError> {
        use crate::genetic_groups::membership::SHARES_SUM_TOLERANCE;
        let Some(structure) = &self.population_structure else {
            return Ok(());
        };
        if self.format_version < FORMAT_THAT_ADDED_THE_POPULATION_STRUCTURE {
            return Err(newer_than_the_files_format(
                "population_structure",
                "section",
                FORMAT_THAT_ADDED_THE_POPULATION_STRUCTURE,
                self.format_version,
            ));
        }
        match structure.groups {
            0 => {
                return Err(refuse(
                    "population_structure.groups",
                    "is 0, and a cohort is at least one group",
                ));
            }
            1 => {
                if !structure.by_sample.is_empty() {
                    return Err(refuse(
                        "population_structure.by_sample",
                        "holds rows, and one group has no shares to give: write `groups = 1` \
                         with no rows",
                    ));
                }
                return Ok(());
            }
            _ => {}
        }
        names_the_samples(
            "population_structure.by_sample",
            structure.by_sample.iter().map(|row| row.sample.as_str()),
            &self.fitted_from.samples,
        )?;
        let groups = structure.groups as usize;
        for row in &structure.by_sample {
            let at = format!("{}.membership", row.path());
            if row.membership.len() != groups {
                return Err(refuse(
                    at,
                    format!(
                        "holds {} shares, and the cohort has {groups} groups",
                        row.membership.len()
                    ),
                ));
            }
            if let Some(share) = row
                .membership
                .iter()
                .find(|share| !(0.0..=1.0).contains(*share))
            {
                return Err(refuse(
                    at,
                    format!("holds {share}, and a share is a fraction in [0, 1]"),
                ));
            }
            let sum: f64 = row.membership.iter().sum();
            if (sum - 1.0).abs() > SHARES_SUM_TOLERANCE {
                return Err(refuse(
                    at,
                    format!("sums to {sum}, and a sample's shares sum to 1"),
                ));
            }
        }
        // **The exact posterior reads each pair's F_ST** for how far each group's frequencies
        // drift from the ancestral one (`calling_exact_posterior_groups.md` §3), so a split
        // carries one a pair.
        let pairs = groups * (groups - 1) / 2;
        if structure.fst_between_groups.len() != pairs {
            return Err(refuse(
                "population_structure.fst_between_groups",
                format!(
                    "holds {} values, and {groups} groups have {pairs} pairs, each with its F_ST",
                    structure.fst_between_groups.len()
                ),
            ));
        }
        if let Some(fst) = structure
            .fst_between_groups
            .iter()
            .find(|fst| !(0.0..=1.0).contains(*fst))
        {
            return Err(refuse(
                "population_structure.fst_between_groups",
                format!("holds {fst}, and an F_ST is a fraction in [0, 1]"),
            ));
        }
        Ok(())
    }

    fn every_inbreeding_coefficient_is_a_fraction(&self) -> Result<(), ParametersFileError> {
        if self.inbreeding.by_sample.is_empty() {
            return Err(refuse(
                "inbreeding.by_sample",
                "is empty, and every sample of a run carries a coefficient",
            ));
        }
        for row in &self.inbreeding.by_sample {
            let at = format!("{}.inbreeding_coefficient", row.path());
            a_warranted_value(
                &at,
                &row.inbreeding_coefficient,
                EvidenceCount::CoveredPositions(0),
            )?;
            // **Half-open at one**, which is the range the type upstream states: a coefficient of
            // one is a sample with no heterozygous site anywhere, and the genotype prior it
            // produces has a zero where a likelihood is multiplied.
            let value = row.inbreeding_coefficient.value;
            if !(0.0..1.0).contains(&value) {
                return Err(refuse(
                    at,
                    format!(
                        "is {value}; an inbreeding coefficient is at or above zero and strictly \
                         below one — at one every heterozygote becomes impossible, and a fitted \
                         estimate should sit well below it"
                    ),
                ));
            }
        }
        Ok(())
    }

    fn the_prior_seed_is_a_pair_of_concentrations(&self) -> Result<(), ParametersFileError> {
        let seed = &self.ordinary_site_prior;
        finite(
            "ordinary_site_prior.reference_concentration",
            seed.reference_concentration,
        )?;
        finite(
            "ordinary_site_prior.alternative_concentration_total",
            seed.alternative_concentration_total,
        )?;
        if seed.reference_concentration <= 0.0 {
            return Err(refuse(
                "ordinary_site_prior.reference_concentration",
                format!(
                    "is {}, and the reference allele carries some belief at every position",
                    seed.reference_concentration
                ),
            ));
        }
        // **Zero is a real answer here and is not floored** — a cohort with no variation at all
        // (spec §3.6) — so this refuses only a negative total.
        if seed.alternative_concentration_total < 0.0 {
            return Err(refuse(
                "ordinary_site_prior.alternative_concentration_total",
                format!(
                    "is {}, and a concentration is not negative; zero is a real answer and means \
                     a cohort with no variation",
                    seed.alternative_concentration_total
                ),
            ));
        }
        Ok(())
    }

    fn the_repeat_tract_numbers_are_what_they_claim(&self) -> Result<(), ParametersFileError> {
        let tracts = &self.repeat_tracts;
        // **Not in a file stamped before format 5**, which had no such key: a file that says an
        // older version and holds it cannot say which format it was written in — the refusal the
        // informational tables of format 4 give.
        if tracts
            .fallback_between_locus_share_with_own_shares
            .is_some()
            && self.format_version < FORMAT_THAT_SPLIT_THE_STATED_SHARE
        {
            return Err(newer_than_the_files_format(
                "repeat_tracts.fallback_between_locus_share_with_own_shares",
                "key",
                FORMAT_THAT_SPLIT_THE_STATED_SHARE,
                self.format_version,
            ));
        }
        a_stated_fallback_share(
            "repeat_tracts.fallback_between_locus_share",
            &tracts.fallback_between_locus_share,
            tracts,
            the_built_in_fallback_share(),
        )?;
        // **The second rung's number takes the same checks, against its own built-in value**; a
        // file from before format 5 has none, and the second rung reads the key above.
        if let Some(with_own_shares) = &tracts.fallback_between_locus_share_with_own_shares {
            a_stated_fallback_share(
                "repeat_tracts.fallback_between_locus_share_with_own_shares",
                with_own_shares,
                tracts,
                the_built_in_fallback_share_with_own_shares(),
            )?;
        }

        for row in &tracts.slippage_by_stratum_and_group {
            let at = row.path();
            a_share(
                &format!("{at}.share_of_reads_that_slip"),
                row.share_of_reads_that_slip,
            )?;
            a_share(&format!("{at}.shorter_share"), row.shorter_share)?;
            // **`fall_off` is checked for being a number and not for an upper bound**, because
            // neither this file's shape nor the fit that produces it documents one. It is how fast
            // two-repeat slips fall off against one-repeat slips, so a value above one would mean
            // the larger slip is the likelier — implausible, but nothing here has established that
            // it is impossible, and refusing a fit nobody has bounded is worse than passing one.
            finite(format!("{at}.fall_off"), row.fall_off)?;
            if row.fall_off < 0.0 {
                return Err(refuse(
                    format!("{at}.fall_off"),
                    format!("is {}, and a fall-off is not negative", row.fall_off),
                ));
            }
            a_level_smoothing(&at, &row.share_of_reads_that_slip_origin.smoothing)?;
            if let Some(reads) = row.share_of_reads_that_slip_origin.expected_slipped_reads {
                finite(
                    format!("{at}.share_of_reads_that_slip_origin.expected_slipped_reads"),
                    reads,
                )?;
            }
            an_own_fit_error(
                &format!("{at}.share_of_reads_that_slip_origin.own_fit_standard_error"),
                row.share_of_reads_that_slip_origin.own_fit_standard_error,
            )?;
            if let Some(samples) = row.samples_fitted_on
                && samples > self.fitted_from.samples.len() as u64
            {
                return Err(refuse(
                    format!("{at}.samples_fitted_on"),
                    format!(
                        "is {samples}, and the file lists {} samples; a stratum is fitted on at \
                         most every one",
                        self.fitted_from.samples.len()
                    ),
                ));
            }
            if row.samples_fitted_on == Some(0) {
                return Err(refuse(
                    format!("{at}.samples_fitted_on"),
                    "is 0, and a fit reads at least one sample; write how many samples the \
                     stratum's fit read, or leave the key out where no subset was drawn",
                ));
            }
            if let Some(shares) = &row.shorter_share_and_fall_off_origin {
                if let Some(reads) = shares.expected_slipped_reads {
                    finite(
                        format!("{at}.shorter_share_and_fall_off_origin.expected_slipped_reads"),
                        reads,
                    )?;
                }
                a_share_smoothing(
                    &format!("{at}.shorter_share_and_fall_off_origin.shorter_share_smoothing"),
                    &shares.shorter_share_smoothing,
                )?;
                a_share_smoothing(
                    &format!("{at}.shorter_share_and_fall_off_origin.fall_off_smoothing"),
                    &shares.fall_off_smoothing,
                )?;
                an_own_fit_error(
                    &format!(
                        "{at}.shorter_share_and_fall_off_origin.shorter_share_own_fit_standard_error"
                    ),
                    shares.shorter_share_own_fit_standard_error,
                )?;
                an_own_fit_error(
                    &format!(
                        "{at}.shorter_share_and_fall_off_origin.fall_off_own_fit_standard_error"
                    ),
                    shares.fall_off_own_fit_standard_error,
                )?;
            }
        }

        for row in &tracts.allele_length_variation_by_stratum {
            let at = format!(
                "repeat_tracts.allele_length_variation_by_stratum[period = {}, reference_repeats = {}]",
                row.period, row.reference_repeats
            );
            an_allele_length_variation(&at, &row.share_of_chromosomes_by_repeat_offset)?;
            a_between_locus_share_error(
                &at,
                row.between_locus_share,
                row.between_locus_share_standard_error,
            )?;
        }
        for row in &tracts.allele_length_variation_by_period {
            let at = format!(
                "repeat_tracts.allele_length_variation_by_period[period = {}]",
                row.period
            );
            an_allele_length_variation(&at, &row.share_of_chromosomes_by_repeat_offset)?;
            // **A period's pool must carry its F.** Nothing writes a pool without one, and
            // calling's ladder has a rung for a stratum's own shares held at the fallback but none
            // for a pooled shape held there (`str_fit_to_calling.md` §3.4); reading one would
            // stop the run where the pool is loaded rather than here, naming the key.
            if row.between_locus_share.is_none() {
                return Err(refuse(
                    format!("{at}.between_locus_share"),
                    "is missing, and a period's pooled allele length variation is used only \
                     together with its own between-locus share; write one, or delete the row",
                ));
            }
        }

        for row in &tracts.substitution_rate_by_stratum {
            let at = format!("{}.rate", row.path());
            a_warranted_value(&at, &row.rate, EvidenceCount::BasesCompared(0))?;
            finite(at.clone(), row.rate.value)?;
            if !(0.0..=1.0).contains(&row.rate.value) {
                return Err(refuse(
                    at,
                    format!(
                        "is {}, and a substitution rate is a probability — the chance one base \
                         inside a tract reads wrong — so it lies between zero and one",
                        row.rate.value
                    ),
                ));
            }
        }
        Ok(())
    }

    fn every_stated_constant_is_in_range(&self) -> Result<(), ParametersFileError> {
        let at = "stated_constants.repeat_tract_outlier_weight";
        let weight = &self.stated_constants.repeat_tract_outlier_weight;
        a_warranted_value(at, weight, EvidenceCount::Reads(0))?;
        no_error_is_computed_for(at, weight)?;
        // **Open at both ends, where every other share here is closed.** The scoring row asserts
        // `0 < weight < 1` (`likelihood::ssr`'s `genotype_log_likelihood_row`), so a zero or a
        // one accepted here becomes a panic several frames later naming a locus rather than the
        // file the number came from — the same shape as the contamination share of exactly one
        // this module already refuses. It is the one number in this file a person is *invited*
        // to edit (spec §3.8), so the ends are the values most worth catching here.
        if !(weight.value > 0.0 && weight.value < 1.0) {
            return Err(refuse(
                at,
                format!(
                    "is {}, and the share of a repeat tract's reads the model cannot explain is \
                     strictly inside zero and one — a zero says no read at a tract can have come \
                     from anywhere but this sample's own copies of it, and a one says none of \
                     them did",
                    weight.value
                ),
            ));
        }
        // **Two of the four warrants, and a `defaulted` one has to be the constant.** Nothing
        // fits this number, so `fitted_here` and `borrowed` are claims about it that no run
        // could make, and the in-memory shape it projects onto
        // ([`RepeatTractOutlierWeight`](crate::calling::likelihood::ssr::RepeatTractOutlierWeight))
        // has nowhere to put them. **The state worth catching is the third one**: a person doing
        // what `doc/devel/ng/spec/parameters_file.md` §7's third bullet invites — copy the file
        // your run wrote and change one line — changes the number and leaves
        // `warrant = "defaulted"` above it. That says *this run took the built-in constant*
        // beside a number that is not the built-in constant, and the file's own header names the
        // fix ("change its warrant to supplied and delete its observations"), so the refusal
        // says it too.
        //
        // **The constant is the one built in when the file was written**, which a file stamped
        // before format 6 records as 0.20: such a file is read, and its run takes today's
        // built-in, since `defaulted` says the writing run chose nothing.
        let built_in = if self.format_version < FORMAT_THAT_LOWERED_THE_OUTLIER_WEIGHT {
            OUTLIER_WEIGHT_BUILT_IN_BEFORE_FORMAT_6
        } else {
            DEFAULT_OUTLIER_WEIGHT
        };
        match weight.warrant {
            Warrant::Supplied => Ok(()),
            Warrant::Defaulted if weight.value == built_in => Ok(()),
            Warrant::Defaulted => Err(refuse(
                at,
                format!(
                    "is {:?}, and its warrant is `defaulted`, which says this run inherited the \
                     built-in {built_in:?}; a number you changed is one the run was handed, so \
                     change the warrant beside it to `supplied`",
                    weight.value
                ),
            )),
            other => Err(refuse(
                at,
                format!(
                    "has the warrant `{}`, and nothing fits this number: it is either the \
                     built-in {built_in:?}, which is `defaulted`, or one you wrote here, which \
                     is `supplied`",
                    the_word_for_warrant(other)
                ),
            )),
        }
    }
}

/// One table keyed by the read-group axis: every id from `0..axis_length`, once each.
fn covers_the_read_groups(
    at: &str,
    ids: impl Iterator<Item = u32>,
    axis_length: usize,
) -> Result<(), ParametersFileError> {
    let mut seen: Vec<u32> = ids.collect();
    seen.sort_unstable();
    if seen.len() != axis_length {
        return Err(refuse(
            at.to_string(),
            format!(
                "holds {} rows where fitted_from.read_groups declares {axis_length}; every table \
                 keyed by a read group carries one row for each, because the run reads them by id \
                 and a missing row is silently a defaulted one",
                seen.len()
            ),
        ));
    }
    for (expected, found) in seen.iter().enumerate() {
        if *found as usize != expected {
            return Err(refuse(
                at.to_string(),
                format!(
                    "names read group {found} where {expected} should be, so it either repeats one \
                     or skips one; the run reads these by id",
                ),
            ));
        }
    }
    Ok(())
}

/// One table keyed by sample name: every declared sample, once each, and no others.
fn names_the_samples<'a>(
    at: &str,
    names: impl Iterator<Item = &'a str>,
    declared: &[String],
) -> Result<(), ParametersFileError> {
    let mut seen: Vec<&str> = names.collect();
    seen.sort_unstable();
    let mut want: Vec<&str> = declared.iter().map(String::as_str).collect();
    want.sort_unstable();
    if seen == want {
        return Ok(());
    }
    // **Name the one that differs rather than printing both lists.** At the top of the committed
    // range a cohort has 3,000 samples, and two 3,000-name lists in an error message is not a
    // message. The first name in one list and not the other is what a reader needs.
    let odd_one_out = seen
        .iter()
        .find(|name| !want.contains(name))
        .or_else(|| want.iter().find(|name| !seen.contains(name)));
    Err(refuse(
        at.to_string(),
        match odd_one_out {
            Some(name) => format!(
                "does not name the same samples as fitted_from.samples: {name:?} is in one and \
                 not the other",
            ),
            // Same set, different multiplicity — a duplicated row.
            None => format!(
                "holds {} rows for {} samples, so it names one of them twice",
                seen.len(),
                want.len()
            ),
        },
    ))
}

/// A short list of read-group ids for a message — `0, 2, 3`.
///
/// **Capped, because the axis is one of the file's cohort-sized ones.** At the top of the
/// committed input range a run has 3,000 read groups (`CLAUDE.md`), and a message that printed all
/// of them would bury the id that is missing under the 2,999 that are not.
fn a_list_of(ids: &[u32]) -> String {
    const AT_MOST: usize = 12;
    let shown: Vec<String> = ids.iter().take(AT_MOST).map(u32::to_string).collect();
    if ids.len() > AT_MOST {
        format!("{} and {} more", shown.join(", "), ids.len() - AT_MOST)
    } else {
        shown.join(", ")
    }
}

/// **One table keyed by the read-group axis whose rows are a subset of it**, rather than a cover.
///
/// **Two tables of the file are sparse by construction** — the slippage-group declaration and the
/// repeat-tract substitution rate — because a row exists only where the run had something to say.
/// What neither may do is name a read group the identity block does not list: the projection keys
/// its map by that id, so a stray one is a number no locus can ever reach, and it is the mirror of
/// the gap [`covers_the_read_groups`] refuses.
fn names_only_the_read_groups(
    at: &str,
    ids: impl Iterator<Item = u32>,
    read_groups: usize,
) -> Result<(), ParametersFileError> {
    for id in ids {
        if id as usize >= read_groups {
            return Err(refuse(
                at.to_string(),
                format!(
                    "names read group {id} and this run has {read_groups}, numbered from zero; a \
                     row keyed to a library the identity block does not list is one nothing can \
                     ever read"
                ),
            ));
        }
    }
    Ok(())
}

/// **One table whose rows each name a different thing.**
///
/// The keys arrive already spelled the way the file spells them, so the refusal can quote the
/// repeated one back — which is what a reader needs and what the projection, having already lost
/// one of the two rows into a map, could not give.
fn names_each_key_once(
    at: &str,
    keys: impl Iterator<Item = String>,
) -> Result<(), ParametersFileError> {
    let mut seen: BTreeSet<String> = BTreeSet::new();
    for key in keys {
        if !seen.insert(key.clone()) {
            return Err(refuse(
                at.to_string(),
                format!(
                    "holds two rows for `{key}`; each row of this table becomes one entry of a \
                     map keyed by exactly those fields, so the second silently replaces the first \
                     and which one a run scored under is the order they happen to sit in"
                ),
            ));
        }
    }
    Ok(())
}

/// The file's own word for a count's unit, for a refusal that has to name one.
fn the_unit_of(count: EvidenceCount) -> &'static str {
    match count {
        EvidenceCount::Reads(_) => "reads",
        EvidenceCount::CoveredPositions(_) => "covered_positions",
        EvidenceCount::BasesCompared(_) => "bases_compared",
    }
}

/// **The format that added `[ordinary_site_prior.fitted_density]` and `[duplicated_positions]`**:
/// 4. A file stamped with an earlier version and holding either is refused.
const FORMAT_THAT_ADDED_THE_INFORMATIONAL_TABLES: u32 = 4;

/// **The format that added `[misread_after_runs]`**: 8. A file stamped earlier and holding it is
/// refused.
const FORMAT_THAT_ADDED_THE_MISREAD_TABLE: u32 = 8;

/// **The format that added `[repeat_tracts_left_out]`**: 7. A file stamped earlier and holding it is
/// refused.
const FORMAT_THAT_ADDED_THE_TRACTS_LEFT_OUT: u32 = 7;
/// The format that added `repeat_tracts.stutter_multiplier_by_read_group`.
const FORMAT_THAT_ADDED_THE_STUTTER_MULTIPLIERS: u32 = 9;
/// Format 9 also added `[repeat_tracts_left_out].by_stratum.interrupted` (`str_interrupted_tracts.md` §4).
const FORMAT_THAT_ADDED_THE_INTERRUPTED_COUNT: u32 = 9;

/// **The format that added `[snp_indel_fit]`**: 10. A file stamped earlier and holding it is refused.
const FORMAT_THAT_ADDED_THE_SNP_INDEL_FIT: u32 = 10;

/// The format that added `[population_structure]`, each sample's share in each genetic group.
const FORMAT_THAT_ADDED_THE_POPULATION_STRUCTURE: u32 = 11;

/// The format that gave the tract ladder's second rung its own stated between-locus share,
/// `repeat_tracts.fallback_between_locus_share_with_own_shares`.
const FORMAT_THAT_SPLIT_THE_STATED_SHARE: u32 = 5;

/// The format that lowered the built-in repeat-tract outlier weight from 0.20 to
/// [`DEFAULT_OUTLIER_WEIGHT`]. A file stamped before it records a `defaulted` weight as 0.20.
const FORMAT_THAT_LOWERED_THE_OUTLIER_WEIGHT: u32 = 6;

/// The built-in repeat-tract outlier weight a file stamped before format 6 records as
/// `defaulted` — the value pvc shipped from 2026-09-03 until format 6.
const OUTLIER_WEIGHT_BUILT_IN_BEFORE_FORMAT_6: f64 = 0.20;

/// The refusal, with the key's path in the file's own spelling.
///
/// **Shared with the projection** (`to_run_parameters`), which refuses in the same words where a
/// value passes every check here and a newtype's own constructor still turns it down — a motif
/// period past the longest this build indexes, say. Two spellings of one refusal is what having
/// one function stops.
pub(super) fn refuse(field: impl Into<String>, problem: impl Into<String>) -> ParametersFileError {
    ParametersFileError::Meaningless {
        field: field.into(),
        problem: problem.into(),
    }
}

/// **The refusal for something a later format added, found in a file stamped older**: a file that
/// says `format_version` 3 and holds a format-4 table cannot say which format it was written in.
///
/// `what` names the kind of thing at `at` — "table", "key" or "count" — and `added_in` is the
/// format that added it.
fn newer_than_the_files_format(
    at: impl Into<String>,
    what: &str,
    added_in: u32,
    format_version: u32,
) -> ParametersFileError {
    refuse(
        at,
        format!(
            "is a format-{added_in} {what} in a file whose `format_version` says \
             {format_version}, so it is not clear which format the file was written in; set \
             `format_version` to the format the file was written in"
        ),
    )
}

/// A number that is a number — refusing `NaN` and both infinities.
///
/// **Its own check rather than a corollary of the range tests**, because `NaN` fails every
/// comparison, so `!(0.0..=1.0).contains(&f64::NAN)` is true and would report a `NaN` as *outside
/// [0, 1]* — which sends a reader looking for a value they will not find in the file.
fn finite(at: impl Into<String>, value: f64) -> Result<(), ParametersFileError> {
    if value.is_finite() {
        return Ok(());
    }
    Err(refuse(
        at,
        format!("is {value}, which is not a number a score can be computed from"),
    ))
}

/// A number of an informational table at `at`: a finite value, and a standard error that is a
/// spread where it has one.
fn an_informational_number(
    at: &str,
    number: &InformationalNumber,
) -> Result<(), ParametersFileError> {
    finite(format!("{at}.value"), number.value)?;
    if let Some(error) = number.standard_error {
        a_standard_error(&format!("{at}.standard_error"), error)?;
    }
    Ok(())
}

/// One of a pair of numbers at `at`: as [`an_informational_number`], and **no standard error where
/// it is marked not separately determined**, refused naming its key.
fn a_paired_number(at: &str, number: &PairedNumber) -> Result<(), ParametersFileError> {
    if !number.separately_determined && number.standard_error.is_some() {
        return Err(refuse(
            format!("{at}.standard_error"),
            "is given for a number marked `separately_determined = false`, and such a number has \
             none: the data do not tell it apart from the other number of its pair, so its \
             curvature error says where the trade left it, not how well it is measured; delete \
             the key",
        ));
    }
    an_informational_number(
        at,
        &InformationalNumber {
            value: number.value,
            standard_error: number.standard_error,
        },
    )
}

/// **A standard error is a spread**: finite and above zero. An error of zero would claim the number
/// known exactly, which no fit can, and the writer leaves the key out rather than write one.
fn a_standard_error(at: &str, error: f64) -> Result<(), ParametersFileError> {
    finite(at, error)?;
    if error <= 0.0 {
        return Err(refuse(
            at,
            format!(
                "is {error}, and a standard error is above zero; leave the key out where there is \
                 none"
            ),
        ));
    }
    Ok(())
}

/// **A misread excess's standard error**: what [`a_warranted_value`] holds every other error to,
/// except that 0 is accepted — the fit writes 0 wherever both rates it compares are 0
/// ([`ParametersFile::the_misread_table_holds_one_row_an_entry`] says where).
fn a_misread_standard_error(
    at: &str,
    warrant: Warrant,
    error: f64,
) -> Result<(), ParametersFileError> {
    let at = format!("{at}.standard_error");
    if warrant == Warrant::Defaulted {
        return Err(refuse(
            at,
            "is written beside a `defaulted` warrant, and nothing determined a stated constant; \
             delete it, or — if you changed the number — delete it and set the warrant to \
             `supplied`",
        ));
    }
    finite(&at, error)?;
    if error < 0.0 {
        return Err(refuse(
            at,
            format!("is {error}, and a standard error is not below zero"),
        ));
    }
    Ok(())
}

/// **The entry of the misread table a row names**, or `None` where no entry has its run lengths
/// and its base.
pub(super) fn the_misread_entry_of(row: &MisreadAfterRunRow) -> Option<RunEntry> {
    let distance = match row.base {
        MisreadBase::NextBase => 1,
        MisreadBase::FurtherOn => 2,
    };
    usize::try_from(row.shortest_run)
        .ok()
        .and_then(|shortest| RunEntry::of(shortest, distance))
        .filter(|entry| {
            let (shortest, longest) = entry.lengths();
            shortest as u64 == row.shortest_run && longest.map(|top| top as u64) == row.longest_run
        })
}

/// **A number this design gives no standard error carries none** (`fit_precision.md` §5.2): the
/// fallback concentration is a median over strata and the outlier weight a stated constant. A run
/// reading one would drop it on the way back out, so the file would not survive its own round trip.
fn no_error_is_computed_for(at: &str, value: &WarrantedValue) -> Result<(), ParametersFileError> {
    if value.standard_error.is_some() {
        return Err(refuse(
            format!("{at}.standard_error"),
            "is written on a number this caller computes no error for; delete it",
        ));
    }
    Ok(())
}

/// **A stratum's own-fit error**, where one is written: a standard error. Every smoothing this
/// build reads — the stratum's own fit, or a point on a penalised curve — was fitted with the
/// stratum's own reads, so any of them may carry one (`fit_precision.md` §5.2).
fn an_own_fit_error(at: &str, error: Option<f64>) -> Result<(), ParametersFileError> {
    match error {
        Some(error) => a_standard_error(at, error),
        None => Ok(()),
    }
}

/// A number that is a share of something: finite, and within `[0, 1]`.
fn a_share(at: &str, value: f64) -> Result<(), ParametersFileError> {
    finite(at, value)?;
    if (0.0..=1.0).contains(&value) {
        return Ok(());
    }
    Err(refuse(
        at.to_string(),
        format!("is {value}, and a share is in [0, 1]"),
    ))
}

/// A value and its warrant: the number is a number, its evidence count is a count, and a
/// defaulted number has no count at all.
///
/// **That last one is the writer's own rule, enforced on the way back in.** A stated constant has
/// nothing behind it, and a count beside one would say that the constant rests on those reads —
/// so the projection out writes no `observations` for a `defaulted` value, of any quantity. A
/// file that carries one is either hand-edited or from another writer, and reading it would put
/// evidence behind a number that has none. **The fix is the one the file's own header teaches**:
/// a number you changed is `supplied`, and a supplied number keeps its count precisely because it
/// was fitted on *some* cohort.
fn a_warranted_value(
    at: &str,
    value: &WarrantedValue,
    counted_in: EvidenceCount,
) -> Result<(), ParametersFileError> {
    finite(at, value.value)?;
    // **`recalibrated` belongs to the base-quality multiplier alone**: it says the reads were
    // charged their recalibration table, which is about that number and no other.
    if value.warrant == Warrant::Recalibrated && !at.ends_with("error_probability_multiplier") {
        return Err(refuse(
            format!("{at}.warrant"),
            "is `recalibrated`, which only the base-quality multiplier can be: it says each read \
             was charged its recalibration table. Write `supplied` for a number you set",
        ));
    }
    if let Some(error) = value.standard_error {
        if value.warrant == Warrant::Defaulted {
            return Err(refuse(
                format!("{at}.standard_error"),
                "is written beside a `defaulted` warrant, and nothing determined a stated \
                 constant; delete it, or — if you changed the number — delete it and set the \
                 warrant to `supplied`",
            ));
        }
        a_standard_error(&format!("{at}.standard_error"), error)?;
    }
    let Some(observations) = value.observations else {
        return Ok(());
    };
    if value.warrant == Warrant::Defaulted {
        return Err(refuse(
            format!("{at}.observations"),
            "is written beside a `defaulted` warrant, and a stated constant has nothing behind \
             it; delete the `observations` table, or — if you changed the number — set the \
             warrant to `supplied`, which keeps its count",
        ));
    }
    // **The unit has to be the one this quantity is fitted over**, and this is the only thing
    // that says so. The projection *in* drops the unit — `Estimate<T>`'s count is a bare `u64`
    // whose unit follows the quantity — and the projection out mints it back from the call site.
    // So a calibration row that says `covered_positions = 812344` reads back as 812,344 reads and
    // is written out under a key the user did not type: a change of meaning, silently, in the one
    // direction spec §1.2 goal 1 forbids. An inbreeding coefficient is fitted over covered
    // reference positions and a repeat-tract substitution rate over bases compared; neither is a
    // read.
    if std::mem::discriminant(&observations) != std::mem::discriminant(&counted_in) {
        return Err(refuse(
            format!("{at}.observations"),
            format!(
                "counts {}, and this number is fitted over {}; the unit is not decoration — the \
                 three differ by orders of magnitude on one cohort, and a run reading this would \
                 report the count under the other name",
                the_unit_of(observations),
                the_unit_of(counted_in)
            ),
        ));
    }
    let (unit, count) = match observations {
        EvidenceCount::Reads(count) => ("reads", count),
        EvidenceCount::CoveredPositions(count) => ("covered_positions", count),
        EvidenceCount::BasesCompared(count) => ("bases_compared", count),
    };
    if count == A_SATURATED_COUNT {
        return Err(refuse(
            format!("{at}.observations.{unit}"),
            format!(
                "is {A_SATURATED_COUNT}, which is the largest integer TOML holds and is what this \
                 writer saturates a count to rather than emit one no reader agrees on; it is a \
                 lost number and not a measurement"
            ),
        ));
    }
    Ok(())
}

/// Neither of a measurement's two counts is a saturation marker.
fn no_count_is_a_saturation(
    at: &str,
    measurement: &ContaminationMeasurement,
) -> Result<(), ParametersFileError> {
    for (key, count) in [
        ("markers_with_reads", measurement.markers_with_reads),
        ("reads_on_markers", measurement.reads_on_markers),
    ] {
        if count == A_SATURATED_COUNT {
            return Err(refuse(
                format!("{at}.{key}"),
                format!(
                    "is {A_SATURATED_COUNT}, which is this writer's saturation marker and not a \
                     count"
                ),
            ));
        }
    }
    Ok(())
}

/// **The checks a stated between-locus share takes, whichever rung it is for**: a warranted value
/// with no unit and no error, an F, and a warrant its file's own rows cannot refute.
fn a_stated_fallback_share(
    at: &str,
    stated: &WarrantedValue,
    tracts: &RepeatTracts,
    built_in: f64,
) -> Result<(), ParametersFileError> {
    // **A median over strata has no count of its own**, so any unit here is wrong; the
    // `defaulted` rule above already refuses one on the flat rung, and `reads` is named only
    // because the check needs a word and this key should carry no `observations` at all.
    a_warranted_value(at, stated, EvidenceCount::Reads(0))?;
    no_error_is_computed_for(at, stated)?;
    // **Whether the number is an F at all comes before what its warrant claims**: a
    // `defaulted` 0 refused for its warrant tells the reader to change the warrant, and doing
    // so only exposes this refusal.
    a_between_locus_share(at, stated.value)?;
    // **Two of the four warrants are claims this file's own rows can refute** — and the
    // other two are not, which is the whole of what changed on 2026-08-30 when the warrant
    // began travelling through `StratumFits` instead of being re-derived by the writer.
    //
    // `fitted_here` says the number is the median of the between-locus shares this file's
    // strata fitted, so a file in which no stratum row carries one has no median to have
    // taken. **A row with shares and no F does not count**: a single-sample run fits every
    // class's shares and no F, and its fallback is the built-in one, `defaulted`.
    // `defaulted` says it is the caller's own constant, so any other number contradicts it —
    // the same rule the outlier weight carries, for the same reason.
    //
    // **`supplied` and `borrowed` are free, and that is the point.** A file demoted under
    // spec §2.1 marks every number `supplied`, including this one; nothing about the strata
    // beside it can say whether the number was handed over. An earlier version of this check
    // required `fitted_here` exactly where any stratum was fitted, which refused every
    // demoted file — recorded here because the check looked complete and was not.
    let warrant = stated.warrant;
    let value = stated.value;
    let no_stratum_has_an_f = tracts
        .allele_length_variation_by_stratum
        .iter()
        .all(|row| row.between_locus_share.is_none());
    if warrant == Warrant::FittedHere && no_stratum_has_an_f {
        return Err(refuse(
            at,
            "is `fitted_here`, and no stratum in this file has a between-locus share of its \
                 own, so there is no median for it to be the median of",
        ));
    }
    if warrant == Warrant::Defaulted && value != built_in {
        return Err(refuse(
            at,
            format!(
                "is {value:?}, and its warrant is `defaulted`, which says no stratum of this \
                     run has a between-locus share and the run fell back to the built-in \
                     {built_in:?}; a number you changed is one the run was handed, so change the \
                     warrant beside it to `supplied`"
            ),
        ));
    }
    Ok(())
}

/// **The fallback's F when no stratum has one**: the F of the built-in concentration, ten
/// chromosomes' worth of belief, which is 1/11.
pub(super) fn the_built_in_fallback_share() -> f64 {
    between_locus_share_of(STATED_FLAT_CONCENTRATION)
        .expect("the built-in concentration, ten, has an F of 1/11")
        .get()
}

/// **The second rung's F when no stratum has one**: the F of
/// [`STATED_OWN_SHARES_CONCENTRATION`], one chromosome's worth of belief, which is one half.
pub(super) fn the_built_in_fallback_share_with_own_shares() -> f64 {
    between_locus_share_of(STATED_OWN_SHARES_CONCENTRATION)
        .expect("the built-in concentration, one, has an F of one half")
        .get()
}

/// **A between-locus share written as a bare number** — the fallback's, which is a warranted
/// value rather than a row's checked [`BetweenLocusShare`]: strictly between 0 and 1, and not so
/// close to 0 that the concentration calling holds it as overflows.
fn a_between_locus_share(at: &str, share: f64) -> Result<(), ParametersFileError> {
    if BetweenLocusShare::new(share).is_some() {
        return Ok(());
    }
    Err(refuse(
        at,
        format!(
            "is {share:?}, and a between-locus share lies strictly between 0 and 1 — 0 would say \
             every locus carries the class's whole variation, 1 that each locus is fixed at one \
             length — and above about 5.6e-309, below which the concentration it stands for is \
             too large to hold"
        ),
    ))
}

/// **A row's error on F**: only beside an F, a standard error (finite and above zero), and not
/// so large against a small F that the concentration's error calling holds,
/// `se(F) / F²`, stops being a number.
fn a_between_locus_share_error(
    at: &str,
    share: Option<BetweenLocusShare>,
    error: Option<f64>,
) -> Result<(), ParametersFileError> {
    let Some(error) = error else {
        return Ok(());
    };
    let at = format!("{at}.between_locus_share_standard_error");
    let Some(share) = share else {
        return Err(refuse(
            at,
            "is written on a row with no `between_locus_share`, and an error is the error of a \
             number; delete it, or write the share it belongs to",
        ));
    };
    a_standard_error(&at, error)?;
    let on_the_concentration = concentration_error_of(share, error);
    if !on_the_concentration.is_finite() {
        return Err(refuse(
            at,
            format!(
                "is {error:?} beside a share of {:?}, which puts the error of the concentration \
                 the run holds, error / share², past the largest number a score can hold",
                share.get()
            ),
        ));
    }
    Ok(())
}

/// An allele length variation's shares: a distribution over an odd number of offsets with a
/// middle. Its between-locus share is checked as the row is read.
fn an_allele_length_variation(at: &str, shares: &[f64]) -> Result<(), ParametersFileError> {
    // **Odd, and at least three.** The array runs from `-span` to `+span` in whole repeat units
    // from the reference length, so the middle entry *is* the reference length; an even count has
    // no middle, and a count below three cannot express a slip in both directions.
    if shares.len() < 3 || shares.len().is_multiple_of(2) {
        return Err(refuse(
            format!("{at}.share_of_chromosomes_by_repeat_offset"),
            format!(
                "holds {} shares; it runs from -span to +span in whole repeats, so the count is \
                 odd and at least three — the middle entry is the reference length itself",
                shares.len()
            ),
        ));
    }
    let mut total = 0.0;
    for (offset, share) in shares.iter().enumerate() {
        a_share(
            &format!("{at}.share_of_chromosomes_by_repeat_offset[{offset}]"),
            *share,
        )?;
        total += *share;
    }
    if (total - 1.0).abs() > SHARES_MAY_MISS_ONE_BY {
        return Err(refuse(
            format!("{at}.share_of_chromosomes_by_repeat_offset"),
            format!(
                "sums to {total}, and an allele length variation is a distribution over the lengths a \
                 tract can take; if you edited one share, the others have to give up what it took"
            ),
        ));
    }
    Ok(())
}

/// A level's smoothing: a penalised curve's strength is above zero.
fn a_level_smoothing(at: &str, smoothing: &LevelSmoothing) -> Result<(), ParametersFileError> {
    let at = format!("{at}.share_of_reads_that_slip_origin.smoothing");
    match smoothing {
        LevelSmoothing::ThisStratum => Ok(()),
        LevelSmoothing::PenalisedCurve { strength, .. } => {
            a_penalised_strength(&format!("{at}.penalised_curve.strength"), *strength)
        }
    }
}

/// The same, for a share's smoothing.
fn a_share_smoothing(at: &str, smoothing: &ShareSmoothing) -> Result<(), ParametersFileError> {
    match smoothing {
        ShareSmoothing::ThisStratum => Ok(()),
        ShareSmoothing::PenalisedCurve { strength, .. } => {
            a_penalised_strength(&format!("{at}.penalised_curve.strength"), *strength)
        }
    }
}

/// A penalised curve's stiffness strength: finite and above zero. At zero the curve does not hold
/// a repeat count's value to its neighbours' at all, and the penalised fit never reports one.
fn a_penalised_strength(at: &str, strength: f64) -> Result<(), ParametersFileError> {
    finite(at, strength)?;
    if strength > 0.0 {
        return Ok(());
    }
    Err(refuse(
        at,
        format!(
            "is {strength}, and a penalised curve's strength is above zero: it says how closely \
             each repeat count's value is held to its neighbours'"
        ),
    ))
}

#[cfg(test)]
mod tests {
    use super::super::tests::{
        THE_ROW_ON_PENALISED_CURVES, THE_ROW_WITH_ONE_OWN_FIT_ERROR, a_file_using_every_shape,
    };
    use super::super::{
        ContaminationFittedFrom, ContaminationMeasurement, EvidenceCount, LevelSmoothing, SeedRung,
        ShareSmoothing, SnpIndelFitAsReturned, Warrant, WarrantedValue,
    };
    use super::*;
    use crate::float;

    /// The fixture with one edit, refused — returning the refusal so a test can read its field.
    #[track_caller]
    fn refused(edit: impl FnOnce(&mut ParametersFile)) -> (String, String) {
        let mut file = a_file_using_every_shape();
        edit(&mut file);
        match file.validate() {
            Ok(()) => panic!("this edit was accepted and should have been refused"),
            Err(ParametersFileError::Meaningless { field, problem }) => {
                // **A message is one line of prose**: a string wrapped without its `\` keeps the
                // next line's indentation, a hole in the middle of what the person reads.
                assert!(!problem.contains("  "), "a run of spaces in: {problem}");
                (field, problem)
            }
            Err(other) => panic!("refused for the wrong reason: {other}"),
        }
    }

    /// The fixture with one edit, accepted.
    #[track_caller]
    fn accepted(edit: impl FnOnce(&mut ParametersFile)) {
        let mut file = a_file_using_every_shape();
        edit(&mut file);
        file.validate()
            .expect("this edit is legitimate and must be accepted");
    }

    /// **A `recalibrated` multiplier is 1**: the reads were charged their table already. Another
    /// value under that warrant is refused, naming the key; the same value marked `supplied` is
    /// the user's own and accepted.
    #[test]
    fn a_recalibrated_multiplier_other_than_one_is_refused_and_a_supplied_one_is_not() {
        let set = |file: &mut ParametersFile, value: f64, warrant: Warrant| {
            let multiplier =
                &mut file.base_quality_calibration.by_read_group[0].error_probability_multiplier;
            multiplier.value = value;
            multiplier.warrant = warrant;
            multiplier.observations = None;
            multiplier.standard_error = None;
        };
        accepted(|file| set(file, 1.0, Warrant::Recalibrated));
        let (field, problem) = refused(|file| set(file, 0.25, Warrant::Recalibrated));
        assert!(field.ends_with("error_probability_multiplier"), "{field}");
        assert!(problem.contains("always 1"), "{problem}");
        accepted(|file| set(file, 0.25, Warrant::Supplied));
    }

    /// **The file this project writes passes its own reader**, which is the check every refusal
    /// below is only meaningful against.
    #[test]
    fn the_file_a_run_writes_is_accepted() {
        a_file_using_every_shape()
            .validate()
            .expect("the writer's own fixture is a file a run can use");
    }

    /// **And so is the smallest file that still says something** — one sample, one read group,
    /// no repeat tracts, no contamination.
    ///
    /// The committed input range starts at a single sample (`CLAUDE.md`), and a `validate` written
    /// against the full fixture alone would happily refuse the bottom of that range by requiring
    /// a table that a one-sample run legitimately leaves empty.
    #[test]
    fn the_smallest_file_that_says_anything_is_accepted() {
        let mut small = a_file_using_every_shape();
        small.contamination = None;
        small.misread_after_runs = None;
        small.fitted_from.samples.truncate(1);
        small.fitted_from.read_groups.truncate(1);
        small.base_quality_calibration.by_read_group.truncate(1);
        small.sequencing_batches.by_read_group.truncate(1);
        small.sequencing_batches.by_sample.truncate(1);
        small.inbreeding.by_sample.truncate(1);
        small.population_structure = None;
        small.repeat_tracts.slippage_group_by_read_group.clear();
        small.repeat_tracts.stutter_multiplier_by_read_group.clear();
        small.repeat_tracts.slippage_by_stratum_and_group.clear();
        small
            .repeat_tracts
            .allele_length_variation_by_stratum
            .clear();
        small
            .repeat_tracts
            .allele_length_variation_by_period
            .clear();
        small.repeat_tracts.substitution_rate_by_stratum.clear();
        // **A run in which no stratum has an F takes the compiled-in share of 1/11**, which
        // is what `defaulted` says; the fixture's `fitted_here` is a claim about a median over
        // strata this file has none of.
        small.repeat_tracts.fallback_between_locus_share = WarrantedValue {
            value: the_built_in_fallback_share(),
            warrant: Warrant::Defaulted,
            observations: None,
            standard_error: None,
        };
        small
            .repeat_tracts
            .fallback_between_locus_share_with_own_shares = Some(WarrantedValue {
            value: the_built_in_fallback_share_with_own_shares(),
            warrant: Warrant::Defaulted,
            observations: None,
            standard_error: None,
        });
        small
            .validate()
            .expect("one sample with no repeat tracts is the bottom of the committed range");
    }

    /// **The sample list is the read-group table's own samples, in first-seen order, once each.**
    ///
    /// Two failures, and neither has a symptom the reader would recognise. A **repeat** gives two
    /// per-sample rows one index, so the second sample's coefficient never lands and the
    /// projection panics several frames from the key. A **different order** does not panic at
    /// all: the projection reads the per-sample tables by name into this list and hands calling a
    /// vector indexed by its position, while the writer writes them in the run's own order, so a
    /// file whose two orders disagree gives every sample its neighbour's inbreeding coefficient
    /// and its neighbour's sequencing batch, silently.
    #[test]
    fn a_sample_list_that_is_not_the_read_group_tables_own_is_refused() {
        let (field, problem) = refused(|file| file.fitted_from.samples.swap(0, 1));
        assert_eq!(field, "fitted_from.samples");
        assert!(problem.contains("its neighbour's numbers"), "{problem}");

        let (field, problem) = refused(|file| {
            let repeated = file.fitted_from.samples[0].clone();
            file.fitted_from.samples.push(repeated);
        });
        assert_eq!(field, "fitted_from.samples");
        assert!(problem.contains("distinct samples"), "{problem}");

        // **A read group naming a sample the list does not hold** — a typo — used to slip past
        // the batching comparison, because the sample side of that lookup simply found nothing
        // and the row was skipped.
        let (field, _) = refused(|file| {
            file.fitted_from.read_groups[1].sample = "TS-l".into();
        });
        assert_eq!(field, "fitted_from.samples");
    }

    /// **A repeat-tract table that names one thing twice is refused, naming the key.**
    ///
    /// Each of these five tables becomes a map keyed by the row's own fields, so a second row for
    /// one key silently replaces the first and which of the two a run scored under is the order
    /// they sit in. `StratumFits::over` carries a release-level assert against exactly this on the
    /// fit's side; a file is the input path where a person copying a row to edit it can produce
    /// one.
    #[test]
    fn a_repeat_tract_table_that_names_one_thing_twice_is_refused() {
        let (field, problem) = refused(|file| {
            let row = file.repeat_tracts.slippage_by_stratum_and_group[0].clone();
            file.repeat_tracts.slippage_by_stratum_and_group.push(row);
        });
        assert_eq!(field, "repeat_tracts.slippage_by_stratum_and_group");
        assert!(
            problem.contains("period = 1, reference_repeats = 30, slippage_group = 0"),
            "the refusal quotes the repeated key back: {problem}"
        );

        for (table, at) in [
            (
                "repeat_tracts.allele_length_variation_by_stratum",
                refused(|file| {
                    let row = file.repeat_tracts.allele_length_variation_by_stratum[0].clone();
                    file.repeat_tracts
                        .allele_length_variation_by_stratum
                        .push(row);
                }),
            ),
            (
                "repeat_tracts.allele_length_variation_by_period",
                refused(|file| {
                    let row = file.repeat_tracts.allele_length_variation_by_period[0].clone();
                    file.repeat_tracts
                        .allele_length_variation_by_period
                        .push(row);
                }),
            ),
            (
                "repeat_tracts.substitution_rate_by_stratum",
                refused(|file| {
                    let row = file.repeat_tracts.substitution_rate_by_stratum[0].clone();
                    file.repeat_tracts.substitution_rate_by_stratum.push(row);
                }),
            ),
            (
                "repeat_tracts.slippage_group_by_read_group",
                refused(|file| {
                    let row = file.repeat_tracts.slippage_group_by_read_group[0];
                    file.repeat_tracts.slippage_group_by_read_group.push(row);
                }),
            ),
        ] {
            assert_eq!(at.0, table);
        }
    }

    /// **A slippage group or batch numbered past the read groups is refused, by name**, rather
    /// than sizing a table by it: `slippage_group = 4000000000` killed a run for memory before
    /// this check existed (found by fuzzing, 2026-10-31).
    #[test]
    fn a_group_numbered_past_the_read_groups_is_refused() {
        let (field, problem) = refused(|file| {
            file.repeat_tracts.slippage_group_by_read_group[0].slippage_group = 4_000_000_000;
        });
        assert_eq!(field, "repeat_tracts.slippage_group_by_read_group");
        assert!(problem.contains("4000000000"), "{problem}");

        let (field, _) = refused(|file| {
            file.repeat_tracts.slippage_by_stratum_and_group[0].slippage_group = 4_000_000_000;
        });
        assert_eq!(field, "repeat_tracts.slippage_by_stratum_and_group");

        let (field, _) = refused(|file| {
            for row in &mut file.sequencing_batches.by_read_group {
                row.batch = 4_000_000_000;
            }
            for row in &mut file.sequencing_batches.by_sample {
                row.batch = 4_000_000_000;
            }
        });
        assert_eq!(field, "sequencing_batches.by_read_group");
    }

    /// **An evidence count spelled in another quantity's unit is refused.**
    ///
    /// The three units differ by orders of magnitude on one cohort, and the projection drops the
    /// unit on the way in — `Estimate<T>`'s count is a bare number whose unit follows the
    /// quantity — so a calibration row counting `covered_positions` reads back as that many
    /// *reads* and is written out under a key the user did not type. This is the only thing that
    /// stops it.
    #[test]
    fn an_evidence_count_in_another_quantitys_unit_is_refused() {
        let (field, problem) = refused(|file| {
            file.base_quality_calibration.by_read_group[0]
                .error_probability_multiplier
                .observations = Some(EvidenceCount::CoveredPositions(812_344));
        });
        assert!(field.ends_with(".observations"), "{field}");
        assert!(
            problem.contains("counts covered_positions") && problem.contains("over reads"),
            "{problem}"
        );

        let (field, _) = refused(|file| {
            file.inbreeding.by_sample[0]
                .inbreeding_coefficient
                .observations = Some(EvidenceCount::Reads(180_600_412));
        });
        assert!(field.starts_with("inbreeding.by_sample"), "{field}");

        let (field, _) = refused(|file| {
            file.repeat_tracts.substitution_rate_by_stratum[0]
                .rate
                .observations = Some(EvidenceCount::Reads(40_122));
        });
        assert!(field.ends_with(".observations"), "{field}");
    }

    /// **A defaulted value carrying an evidence count is refused**, which is the writer's own
    /// rule read back in: a stated constant has nothing behind it, and a count beside one says
    /// the constant rests on those reads.
    #[test]
    fn a_defaulted_value_that_claims_evidence_is_refused() {
        let (field, problem) = refused(|file| {
            file.base_quality_calibration.by_read_group[1]
                .error_probability_multiplier
                .observations = Some(EvidenceCount::Reads(4));
        });
        assert!(field.ends_with(".observations"), "{field}");
        assert!(
            problem.contains("set the warrant to `supplied`"),
            "{problem}"
        );
    }

    /// **The fallback concentration's warrant is decided by the file's own strata**, so a claim
    /// its rows refute is refused rather than silently rewritten on the way out.
    #[test]
    fn a_fallback_warrant_the_files_own_strata_refute_is_refused() {
        // **`fitted_here` says the number is a median of this file's fitted strata**, so a file
        // that names none has nothing for it to be the median of.
        let (field, problem) = refused(|file| {
            file.repeat_tracts
                .allele_length_variation_by_stratum
                .clear();
        });
        assert_eq!(field, "repeat_tracts.fallback_between_locus_share");
        assert!(
            problem.contains("no median for it to be the median of"),
            "{problem}"
        );

        // **Nor does a file whose strata have shares and no F**, which is what a one-sample run
        // writes: every class with reads gets its own shares and none gets an F. Counting rows
        // rather than Fs, as this check did before format 3, let that file claim a median.
        let (field, problem) = refused(|file| {
            for row in &mut file.repeat_tracts.allele_length_variation_by_stratum {
                row.between_locus_share = None;
                row.between_locus_share_standard_error = None;
            }
        });
        assert_eq!(field, "repeat_tracts.fallback_between_locus_share");
        assert!(
            problem.contains("no stratum in this file has a between-locus share"),
            "{problem}"
        );

        // **`defaulted` says the number is the caller's own constant**, so any other number
        // contradicts it — the rule the outlier weight carries, for the same reason.
        let (field, problem) = refused(|file| {
            file.repeat_tracts.fallback_between_locus_share.warrant = Warrant::Defaulted;
        });
        assert_eq!(field, "repeat_tracts.fallback_between_locus_share");
        assert!(
            problem.contains("is 0.22222222222222224, and its warrant is `defaulted`"),
            "{problem}"
        );
        // **The same closing clause the other two `defaulted` keys carry**, so a reader who has
        // met one refusal can act on this one without re-reading it
        // (`parameters_file::defaults`'s own test holds all three together).
        assert!(
            problem.ends_with(
                "a number you changed is one the run was handed, so change the warrant beside it \
                 to `supplied`"
            ),
            "{problem}"
        );
    }

    /// **⚑ A demoted file marks this number `supplied`, and that is accepted** — which the check
    /// above forbade until 2026-08-30.
    ///
    /// Spec §2.1 demotes every number of a file fitted under another census to `supplied`,
    /// wholesale. An earlier version of the rule required `fitted_here` exactly where any
    /// stratum was fitted, so a demoted file — every number `supplied`, the strata still listed
    /// — was refused by the caller that had just demoted it. The warrant travels through
    /// `StratumFits` now rather than being re-derived from the strata, and `supplied` and
    /// `borrowed` are free.
    #[test]
    fn the_warrant_a_demoted_file_carries_on_the_bottom_rung_is_accepted() {
        for warrant in [Warrant::Supplied, Warrant::Borrowed] {
            accepted(|file| {
                file.repeat_tracts.fallback_between_locus_share.warrant = warrant;
            });
            // And with no fitted stratum beside it either, which is the other half of the
            // shape the old rule keyed on.
            accepted(|file| {
                file.repeat_tracts
                    .allele_length_variation_by_stratum
                    .clear();
                file.repeat_tracts.fallback_between_locus_share.warrant = warrant;
                file.repeat_tracts
                    .fallback_between_locus_share_with_own_shares
                    .as_mut()
                    .expect("the fixture writes the second rung's share")
                    .warrant = warrant;
            });
        }
    }

    /// **This build reads versions 12 to 15.** Every version below 12 — 0, never written;
    /// 1 and 2, written only by the fit deleted on 2026-10-16; 3 to 11 — is refused naming
    /// `format_version` and saying the file predates base-quality recalibration (2026-12-09),
    /// whose multipliers would count the same errors twice. A version above it is refused as a
    /// newer build's. The fixture at 15 is accepted, and so is the same file stamped 12 to 14.
    #[test]
    fn a_version_this_build_does_not_read_is_refused() {
        for version in 0..12 {
            let (field, problem) = refused(|file| file.format_version = version);
            assert_eq!(field, "format_version");
            assert!(
                problem.starts_with(&format!(
                    "is {version}, from before base-quality recalibration"
                )),
                "{problem}"
            );
            assert!(problem.contains("count the same errors twice"), "{problem}");
            assert!(problem.contains("(version 15)"), "{problem}");
        }
        let (field, problem) = refused(|file| file.format_version = 16);
        assert_eq!(field, "format_version");
        assert!(problem.contains("written by a newer build"), "{problem}");
        accepted(|file| file.format_version = 15);
        accepted(|file| file.format_version = 14);
        accepted(|file| file.format_version = 13);
        accepted(|file| file.format_version = 12);
    }

    /// **`[misplacement]` in a file stamped 13 is refused**, naming the section: format 13 had no
    /// such section. Stamped 14 it is accepted.
    #[test]
    fn the_misplacement_section_is_refused_in_a_file_before_format_fourteen() {
        let (field, _) = refused(|file| {
            file.format_version = 13;
            file.misplacement = Some(super::super::tests_support::a_misplacement_section());
        });
        assert_eq!(field, "misplacement");
        accepted(|file| {
            file.misplacement = Some(super::super::tests_support::a_misplacement_section());
        });
    }

    /// **Each refusal of a `[misplacement]` row that does not hold what its writer writes**
    /// (`read_stray_floor_in_census.md` §4.4), each naming the key: an `estimate_parameters` row
    /// in a format-14 file, with a route that command never takes, with a floor it says it does not
    /// believe, without its `E[1 − p]` or its
    /// position count, or with an `E[1 − p]` that is no probability; a `first_pass` row carrying
    /// the `E[1 − p]` keys; a writer the format does not know; and two rows for one read group.
    /// The row as written is accepted, beside first-pass rows.
    #[test]
    fn a_misplacement_row_that_does_not_hold_what_its_writer_writes_is_refused() {
        use crate::calling::parameters_file::MisplacementReadGroupRow;
        use crate::calling::parameters_file::tests_support::{
            a_misplacement_section, an_estimate_parameters_row,
        };
        let with = |edit: fn(&mut MisplacementReadGroupRow)| {
            move |file: &mut ParametersFile| {
                let mut section = a_misplacement_section();
                let mut row = an_estimate_parameters_row();
                edit(&mut row);
                section.read_groups.push(row);
                file.misplacement = Some(section);
            }
        };
        accepted(with(|_| {}));
        accepted(with(|row| {
            row.fitted_from = "no_floor".to_owned();
            row.floor = None;
            row.foreign_share = None;
            row.foreign_share_from = "none".to_owned();
        }));
        // A deep read group whose floor is not believed: its row holds neither floor nor share.
        accepted(with(|row| {
            row.fitted_from = "floor_not_credible".to_owned();
            row.floor = None;
            row.foreign_share = None;
            row.foreign_share_from = "none".to_owned();
        }));
        let at = "misplacement.read_groups[2]";
        type Edit = fn(&mut MisplacementReadGroupRow);
        let cases: [(Edit, &str); 7] = [
            (
                |row| row.fitted_from = "floor_not_credible".to_owned(),
                "fitted_from",
            ),
            (
                |row| row.fitted_from = "settled_sites".to_owned(),
                "fitted_from",
            ),
            (
                |row| row.expected_reference_in_foreign = None,
                "expected_reference_in_foreign",
            ),
            (
                |row| row.expected_reference_in_foreign = Some(0.0),
                "expected_reference_in_foreign",
            ),
            (
                |row| row.expected_reference_in_foreign = Some(f64::NAN),
                "expected_reference_in_foreign",
            ),
            (
                |row| row.reference_in_foreign_positions = None,
                "reference_in_foreign_positions",
            ),
            (|row| row.fitted_by = "someone_else".to_owned(), "fitted_by"),
        ];
        for (edit, key) in cases {
            let (field, _) = refused(with(edit));
            assert_eq!(field, format!("{at}.{key}"));
        }
        let (field, problem) = refused(|file| {
            with(|_| {})(file);
            file.format_version = 14;
        });
        assert_eq!(field, format!("{at}.fitted_by"));
        assert!(problem.contains("format-15"), "{problem}");
        let (field, _) = refused(with(|row| {
            row.fitted_by = "first_pass".to_owned();
            row.fitted_from = "settled_sites".to_owned();
            row.foreign_share = None;
        }));
        assert_eq!(field, format!("{at}.expected_reference_in_foreign"));
        let (field, problem) = refused(with(|row| {
            row.sample = "plant_b".to_owned();
            row.read_group = 0;
        }));
        assert_eq!(field, at);
        assert!(problem.contains("second row"), "{problem}");
    }

    /// **Each number of `[misplacement]` is a number in its range, or the file is refused naming
    /// the key** (review 2026-12-23): a floor and a class's chance are probabilities, a foreign
    /// share is at most one half, a class's reads are not negative, and none is `NaN` or infinite.
    /// Until then nothing here checked them. Calling refused a chance or a share out of range,
    /// later and without the key's place in the file, and never looked at the floor or the reads;
    /// and a `NaN` among them was written as `NaN`, which is not TOML, so the file
    /// `estimate-parameters` had just checked and written could not be read back.
    #[test]
    fn a_misplacement_number_out_of_its_range_is_refused() {
        use crate::calling::parameters_file::tests_support::a_misplacement_section;
        use crate::calling::parameters_file::{MisplacementClassRow, MisplacementReadGroupRow};
        let row = |edit: fn(&mut MisplacementReadGroupRow)| {
            move |file: &mut ParametersFile| {
                let mut section = a_misplacement_section();
                edit(&mut section.read_groups[0]);
                file.misplacement = Some(section);
            }
        };
        let class = |edit: fn(&mut MisplacementClassRow)| {
            move |file: &mut ParametersFile| {
                let mut section = a_misplacement_section();
                edit(&mut section.classes[0]);
                file.misplacement = Some(section);
            }
        };
        accepted(row(|row| row.floor = Some(0.0)));
        accepted(class(|class| class.chance = 1.0));
        accepted(class(|class| class.reads = 0.0));
        type RowEdit = fn(&mut MisplacementReadGroupRow);
        let rows: [(RowEdit, &str); 5] = [
            (|row| row.floor = Some(f64::NAN), "floor"),
            (|row| row.floor = Some(1.5), "floor"),
            (|row| row.floor = Some(-0.1), "floor"),
            (|row| row.foreign_share = Some(f64::NAN), "foreign_share"),
            (|row| row.foreign_share = Some(0.6), "foreign_share"),
        ];
        for (edit, key) in rows {
            let (field, _) = refused(|file| {
                row(edit)(file);
                // A format in which a first-pass row may hold a share, so the share's own value
                // is what is refused.
                file.format_version = 14;
            });
            assert_eq!(field, format!("misplacement.read_groups[0].{key}"));
        }
        type ClassEdit = fn(&mut MisplacementClassRow);
        let classes: [(ClassEdit, &str); 5] = [
            (|class| class.chance = f64::NAN, "chance"),
            (|class| class.chance = 1.5, "chance"),
            (|class| class.reads = f64::INFINITY, "reads"),
            (|class| class.reads = f64::NAN, "reads"),
            (|class| class.reads = -1.0, "reads"),
        ];
        for (edit, key) in classes {
            let (field, _) = refused(class(edit));
            assert_eq!(field, format!("misplacement.classes[0].{key}"));
        }
    }

    /// **From format 15, a `first_pass` row is a shallow sample's** (`read_stray_floor_in_census.md`
    /// §5.2): one that says `own_reads`, or holds a foreign share, is refused naming the key; in a
    /// format-14 file, whose first pass fitted deep samples too, both are accepted.
    #[test]
    fn a_first_pass_row_of_format_fifteen_never_fits_own_reads_nor_holds_a_share() {
        use crate::calling::parameters_file::MisplacementReadGroupRow;
        use crate::calling::parameters_file::tests_support::a_misplacement_section;
        let with = |format: u32, edit: fn(&mut MisplacementReadGroupRow)| {
            move |file: &mut ParametersFile| {
                let mut section = a_misplacement_section();
                edit(&mut section.read_groups[0]);
                file.misplacement = Some(section);
                file.format_version = format;
            }
        };
        type Edit = fn(&mut MisplacementReadGroupRow);
        let own_reads: Edit = |row| row.fitted_from = "own_reads".to_owned();
        let a_share: Edit = |row| {
            row.foreign_share = Some(0.000_375);
            row.foreign_share_from = "floor".to_owned();
        };
        accepted(with(15, |_| {}));
        let at = "misplacement.read_groups[0]";
        let (field, problem) = refused(with(15, own_reads));
        assert_eq!(field, format!("{at}.fitted_from"));
        assert!(problem.contains("estimate-parameters"), "{problem}");
        let (field, _) = refused(with(15, a_share));
        assert_eq!(field, format!("{at}.foreign_share"));
        accepted(with(14, own_reads));
        accepted(with(14, a_share));
    }

    /// **`[autozygosity]` in a file stamped 12 is refused**, naming the section: format 12 had no
    /// such section. Stamped 13 it is accepted.
    #[test]
    fn the_autozygosity_section_is_refused_in_a_file_before_format_thirteen() {
        use crate::calling::parameters_file::{Autozygosity, AutozygosityRow};
        let section = || {
            Some(Autozygosity {
                segments_file: None,
                by_sample: vec![AutozygosityRow {
                    sample: "plant_a".to_owned(),
                    autozygous_segment_bp: 812_345.0,
                    non_autozygous_segment_bp: 54_321.0,
                    autozygous_share: 0.875,
                    false_heterozygote_rate: 0.000_125,
                    cluster_share: 0.004_5,
                    genotype_frequencies: "cohort_frequency".to_owned(),
                    sites: 4_321,
                    segments: 17,
                    outcome: "segments".to_owned(),
                    evidence_of_inbreeding: 1_234.5,
                    decided_share: 0.9375,
                    expected_switches_per_mb: 0.5,
                    likelihood_gain_per_site: 0.031_25,
                    sites_per_mb: 812.5,
                }],
            })
        };
        let (field, _) = refused(|file| {
            file.format_version = 12;
            file.autozygosity = section();
        });
        assert_eq!(field, "autozygosity");
        accepted(|file| file.autozygosity = section());
    }

    /// **`[snp_indel_fit]` refuses a number a fit cannot start from, a doubled row, and a read
    /// group the file does not list** — each of which the fit would otherwise take as it stands.
    #[test]
    fn the_snp_indel_fit_refuses_what_a_fit_cannot_start_from() {
        fn table(file: &mut ParametersFile) -> &mut SnpIndelFitAsReturned {
            file.snp_indel_fit.as_mut().expect("in the fixture")
        }
        let at = "snp_indel_fit";
        let (field, _) = refused(|file| table(file).by_sample[0].homozygote_excess = 1.2);
        assert_eq!(
            field,
            format!("{at}.by_sample[sample = \"S1\"].homozygote_excess")
        );
        let (field, _) = refused(|file| table(file).by_read_group[0].ordinary_error_rate = 0.0);
        assert_eq!(field, format!("{at}.by_read_group[read_group = 0]"));
        let (field, _) = refused(|file| table(file).mismapped_share = -0.1);
        assert_eq!(field, format!("{at}.mismapped_share"));
        let (field, _) = refused(|file| table(file).segregating_shape_b = 0.0);
        assert_eq!(field, format!("{at}.segregating_shape_b"));
        let (field, _) = refused(|file| table(file).fixed_non_reference_share = 0.5);
        assert_eq!(field, format!("{at}.fixed_non_reference_share"));
        let (field, problem) = refused(|file| {
            let row = table(file).by_sample[0].clone();
            table(file).by_sample.push(row);
        });
        assert_eq!(field, format!("{at}.by_sample[sample = \"S1\"]"));
        assert!(problem.contains("twice"), "{problem}");
        let (field, problem) = refused(|file| table(file).by_read_group[0].read_group = 7);
        assert_eq!(field, format!("{at}.by_read_group[read_group = 7]"));
        assert!(problem.contains("does not list"), "{problem}");
    }

    /// **A sample name in a `[snp_indel_fit]` path is quoted**, as it is in `[inbreeding]`'s, so a
    /// name that holds the path's own punctuation still reads as one name.
    #[test]
    fn a_snp_indel_fit_path_quotes_the_sample_name() {
        let (field, _) = refused(|file| {
            let row = &mut file
                .snp_indel_fit
                .as_mut()
                .expect("in the fixture")
                .by_sample[0];
            row.sample = "S1], by_read_group[0".into();
            row.homozygote_excess = 1.2;
        });
        assert_eq!(
            field,
            r#"snp_indel_fit.by_sample[sample = "S1], by_read_group[0"].homozygote_excess"#
        );
    }

    /// **A `defaulted` outlier weight is the built-in of the format the file says it was written
    /// in**: 0.20 before format 6, [`DEFAULT_OUTLIER_WEIGHT`] from it on. The old built-in in a
    /// current file is a number somebody changed and left marked `defaulted`.
    ///
    /// **The other half — the current built-in in a file stamped before format 6 — can no longer
    /// be reached**: since 2026-12-09 such a file is refused at its `format_version` first, which
    /// `a_later_formats_key_in_an_older_file_is_refused_by_the_version_first` pins.
    #[test]
    fn a_defaulted_outlier_weight_is_the_built_in_of_its_own_format() {
        let (field, problem) = refused(|file| {
            file.stated_constants.repeat_tract_outlier_weight.value =
                OUTLIER_WEIGHT_BUILT_IN_BEFORE_FORMAT_6;
        });
        assert_eq!(field, "stated_constants.repeat_tract_outlier_weight");
        assert!(problem.contains("change the warrant"), "{problem}");
    }

    /// **The informational tables of format 4 hold numbers, and a marked number carries no error**
    /// (`parameter_prepass_joint_fit.md` §2.1.3). Each edit to the fixture — which marks the
    /// density's pair and not the duplicated class's — is refused naming its key: a marked number
    /// given a `standard_error`; a value that is not a number, in either table; a standard error at
    /// zero. Both tables absent, as a version-3 file reads, are accepted, and so is a pair that is
    /// separately determined with its errors.
    #[test]
    fn the_informational_tables_are_refused_where_they_mean_nothing() {
        let (field, problem) = refused(|file| {
            if let Some(density) = file.ordinary_site_prior.fitted_density.as_mut() {
                density.invariant_share.standard_error = Some(0.068);
            }
        });
        assert_eq!(
            field,
            "ordinary_site_prior.fitted_density.invariant_share.standard_error"
        );
        assert!(
            problem.contains("separately_determined = false"),
            "{problem}"
        );
        let (field, _) = refused(|file| {
            if let Some(duplicated) = file.duplicated_positions.as_mut() {
                duplicated.carrier_shape_a.separately_determined = false;
            }
        });
        assert_eq!(field, "duplicated_positions.carrier_shape_a.standard_error");
        for bad in [f64::NAN, f64::INFINITY] {
            let (field, _) = refused(|file| {
                if let Some(density) = file.ordinary_site_prior.fitted_density.as_mut() {
                    density.expected_heterozygosity.value = bad;
                }
            });
            assert_eq!(
                field,
                "ordinary_site_prior.fitted_density.expected_heterozygosity.value"
            );
            let (field, _) = refused(|file| {
                if let Some(duplicated) = file.duplicated_positions.as_mut() {
                    duplicated.stated_frequency = bad;
                }
            });
            assert_eq!(field, "duplicated_positions.stated_frequency");
        }
        let (field, _) = refused(|file| {
            if let Some(duplicated) = file.duplicated_positions.as_mut() {
                duplicated.carrier_shape_b.standard_error = Some(0.0);
            }
        });
        assert_eq!(field, "duplicated_positions.carrier_shape_b.standard_error");
        accepted(|file| {
            file.ordinary_site_prior.fitted_density = None;
            file.duplicated_positions = None;
        });
        accepted(|file| {
            if let Some(density) = file.ordinary_site_prior.fitted_density.as_mut() {
                density.invariant_share.separately_determined = true;
                density.invariant_share.standard_error = Some(0.068);
            }
        });
    }

    /// **A later format's table or key in a file stamped older is refused — and since 2026-12-09
    /// the version check is what refuses it.** Each edit below was refused naming the table or key
    /// it added, because a file holding it while stamped older cannot say which format it was
    /// written in: a format-4 table at 3, format 5's second-rung share at 4, the current outlier
    /// weight marked `defaulted` at 5, the format-7 table at 6, a format-9 count or table at 8,
    /// the format-10 table at 9. Every one of those stamps is now below 12, so each file is
    /// refused at `format_version` as predating base-quality recalibration before any table is
    /// looked at — and still refused, which is what matters to a person holding one.
    #[test]
    fn a_later_formats_key_in_an_older_file_is_refused_by_the_version_first() {
        type Edit = fn(&mut ParametersFile);
        let mis_stamped: [(u32, &str, Edit); 7] = [
            (3, "a format-4 table", |file| {
                file.repeat_tracts_left_out = None;
                file.repeat_tracts.stutter_multiplier_by_read_group.clear();
                file.misread_after_runs = None;
                file.snp_indel_fit = None;
                file.duplicated_positions = None;
            }),
            (4, "format 5's second-rung share", |file| {
                file.repeat_tracts_left_out = None;
                file.repeat_tracts.stutter_multiplier_by_read_group.clear();
                file.misread_after_runs = None;
                file.snp_indel_fit = None;
            }),
            (5, "the current outlier weight marked defaulted", |file| {
                file.repeat_tracts_left_out = None;
                file.repeat_tracts.stutter_multiplier_by_read_group.clear();
                file.misread_after_runs = None;
                file.snp_indel_fit = None;
            }),
            (6, "the format-7 table", |_| {}),
            (8, "a format-9 interrupted count", |file| {
                file.repeat_tracts.stutter_multiplier_by_read_group.clear();
            }),
            (8, "the format-9 stutter table", |file| {
                file.snp_indel_fit = None;
                without_the_interrupted_counts(file);
            }),
            (9, "the format-10 table", |_| {}),
        ];
        for (version, holding, edit) in mis_stamped {
            let (field, problem) = refused(|file| {
                file.format_version = version;
                edit(file);
            });
            assert_eq!(
                field, "format_version",
                "a version-{version} file holding {holding}: {problem}"
            );
            assert!(
                problem.starts_with(&format!(
                    "is {version}, from before base-quality recalibration"
                )),
                "a version-{version} file holding {holding}: {problem}"
            );
        }
    }

    /// **A format-9 file's `[repeat_tracts_left_out]` with its interrupted counts at zero**, as a
    /// file from before format 9 reads them.
    fn without_the_interrupted_counts(file: &mut ParametersFile) {
        if let Some(left_out) = file.repeat_tracts_left_out.as_mut() {
            for row in &mut left_out.by_stratum {
                row.interrupted = 0;
            }
        }
    }

    /// **What version 2 added is checked as the rest is.** A standard error is a spread — finite
    /// and above zero — and a `defaulted` number carries none, as it carries no count; an own-fit
    /// error sits only beside a number that is the stratum's own fit; a stratum is fitted on at
    /// least one sample; the SNP/indel fit's starts are numbered from one, and only a start that
    /// agreed names an earlier one. Each edit is made to the fixture, which is accepted as it
    /// stands, and refused naming its key.
    #[test]
    fn every_key_version_two_added_is_refused_where_it_means_nothing() {
        use super::super::StartOutcome;
        let calibration = "base_quality_calibration.by_read_group[read_group = 0].error_probability_multiplier.standard_error";
        for bad in [0.0, -0.01, f64::NAN, f64::INFINITY] {
            let (field, _) = refused(|file| {
                file.base_quality_calibration.by_read_group[0]
                    .error_probability_multiplier
                    .standard_error = Some(bad);
            });
            assert_eq!(field, calibration, "an error of {bad}");
        }
        let (field, problem) = refused(|file| {
            let defaulted = &mut file.base_quality_calibration.by_read_group[1];
            defaulted.error_probability_multiplier.standard_error = Some(0.01);
        });
        assert!(
            field.ends_with("error_probability_multiplier.standard_error"),
            "{field}"
        );
        assert!(problem.contains("`defaulted`"), "{problem}");

        let (field, _) = refused(|file| {
            file.repeat_tracts.slippage_by_stratum_and_group[0]
                .share_of_reads_that_slip_origin
                .own_fit_standard_error = Some(0.0);
        });
        assert!(field.ends_with("own_fit_standard_error"), "{field}");
        let (field, _) = refused(|file| {
            file.repeat_tracts.slippage_by_stratum_and_group[0].samples_fitted_on = Some(0);
        });
        assert!(field.ends_with("samples_fitted_on"), "{field}");

        let starts = |file: &mut ParametersFile| {
            file.fitted_from
                .snp_indel_fit_starts
                .as_mut()
                .expect("the fixture records its starts")
                .clone()
        };
        let (field, _) = refused(|file| {
            let mut renumbered = starts(file);
            renumbered[1].start = 3;
            file.fitted_from.snp_indel_fit_starts = Some(renumbered);
        });
        assert_eq!(field, "fitted_from.snp_indel_fit_starts[1].start");
        let (field, problem) = refused(|file| {
            let mut later = starts(file);
            later[1].agreed_with_start = Some(2);
            file.fitted_from.snp_indel_fit_starts = Some(later);
        });
        assert_eq!(
            field,
            "fitted_from.snp_indel_fit_starts[1].agreed_with_start"
        );
        assert!(problem.contains("an earlier start"), "{problem}");
        let (field, _) = refused(|file| {
            let mut unnamed = starts(file);
            unnamed[1].agreed_with_start = None;
            file.fitted_from.snp_indel_fit_starts = Some(unnamed);
        });
        assert_eq!(
            field,
            "fitted_from.snp_indel_fit_starts[1].agreed_with_start"
        );
        let (field, _) = refused(|file| {
            let mut converged_and_agreed = starts(file);
            converged_and_agreed[0].ended = StartOutcome::Converged;
            converged_and_agreed[0].agreed_with_start = Some(1);
            file.fitted_from.snp_indel_fit_starts = Some(converged_and_agreed);
        });
        assert_eq!(
            field,
            "fitted_from.snp_indel_fit_starts[0].agreed_with_start"
        );
        let (field, problem) = refused(|file| {
            let mut with_a_start_that_never_converged = starts(file);
            with_a_start_that_never_converged[0].ended = StartOutcome::AtThePassLimit;
            file.fitted_from.snp_indel_fit_starts = Some(with_a_start_that_never_converged);
        });
        assert_eq!(
            field,
            "fitted_from.snp_indel_fit_starts[1].agreed_with_start"
        );
        assert!(problem.contains("converged"), "{problem}");
        let (field, _) = refused(|file| {
            let mut naming_no_start = starts(file);
            naming_no_start[1].agreed_with_start = Some(0);
            file.fitted_from.snp_indel_fit_starts = Some(naming_no_start);
        });
        assert_eq!(
            field,
            "fitted_from.snp_indel_fit_starts[1].agreed_with_start"
        );
        let (field, _) = refused(|file| file.fitted_from.snp_indel_fit_starts = Some(Vec::new()));
        assert_eq!(field, "fitted_from.snp_indel_fit_starts");

        let (field, _) = refused(|file| {
            file.repeat_tracts.slippage_by_stratum_and_group[0].samples_fitted_on =
                Some(file.fitted_from.samples.len() as u64 + 1);
        });
        assert!(field.ends_with("samples_fitted_on"), "{field}");
        accepted(|file| {
            file.repeat_tracts.slippage_by_stratum_and_group[0].samples_fitted_on =
                Some(file.fitted_from.samples.len() as u64);
        });
        // The two numbers this design computes no error for.
        let (field, _) = refused(|file| {
            file.stated_constants
                .repeat_tract_outlier_weight
                .standard_error = Some(0.01);
        });
        assert_eq!(
            field,
            "stated_constants.repeat_tract_outlier_weight.standard_error"
        );
        let (field, _) = refused(|file| {
            file.repeat_tracts
                .fallback_between_locus_share
                .standard_error = Some(0.1);
        });
        assert_eq!(
            field,
            "repeat_tracts.fallback_between_locus_share.standard_error"
        );
    }

    /// **A file of each version from 3 to 11, shaped as that version wrote it, is refused at its
    /// `format_version`** as predating base-quality recalibration (2026-12-09). Until then each
    /// was accepted — without the keys and tables later versions added, and with the outlier
    /// weight at the 0.20 a build before format 6 recorded — so this is the refusal a person
    /// pointing an old run's file at this build meets, rather than one about a table.
    #[test]
    fn a_file_of_each_older_version_as_it_was_written_is_refused_as_predating_recalibration() {
        type Shape = fn(&mut ParametersFile);
        let as_written_before_format_6 = |file: &mut ParametersFile| {
            file.stated_constants.repeat_tract_outlier_weight.value =
                OUTLIER_WEIGHT_BUILT_IN_BEFORE_FORMAT_6;
        };
        let shapes: [(u32, Shape); 9] = [
            (3, |file| {
                file.repeat_tracts_left_out = None;
                file.repeat_tracts.stutter_multiplier_by_read_group.clear();
                file.misread_after_runs = None;
                file.snp_indel_fit = None;
                file.repeat_tracts
                    .fallback_between_locus_share_with_own_shares = None;
                file.fitted_from.snp_indel_fit_starts = None;
                file.ordinary_site_prior.fitted_density = None;
                file.duplicated_positions = None;
            }),
            (4, |file| {
                file.repeat_tracts_left_out = None;
                file.repeat_tracts.stutter_multiplier_by_read_group.clear();
                file.misread_after_runs = None;
                file.snp_indel_fit = None;
                file.repeat_tracts
                    .fallback_between_locus_share_with_own_shares = None;
            }),
            (5, |file| {
                file.repeat_tracts_left_out = None;
                file.repeat_tracts.stutter_multiplier_by_read_group.clear();
                file.misread_after_runs = None;
                file.snp_indel_fit = None;
            }),
            (6, |file| {
                file.repeat_tracts_left_out = None;
                file.repeat_tracts.stutter_multiplier_by_read_group.clear();
                file.misread_after_runs = None;
                file.snp_indel_fit = None;
            }),
            (7, |file| {
                file.repeat_tracts.stutter_multiplier_by_read_group.clear();
                file.misread_after_runs = None;
                file.snp_indel_fit = None;
                without_the_interrupted_counts(file);
            }),
            (8, |file| {
                file.repeat_tracts.stutter_multiplier_by_read_group.clear();
                file.snp_indel_fit = None;
                without_the_interrupted_counts(file);
            }),
            (9, |file| file.snp_indel_fit = None),
            (10, |file| file.population_structure = None),
            (11, |_| {}),
        ];
        for (version, shape) in shapes {
            let (field, problem) = refused(|file| {
                file.format_version = version;
                shape(file);
                if version < 6 {
                    as_written_before_format_6(file);
                }
            });
            assert_eq!(field, "format_version", "version {version}");
            assert!(
                problem.starts_with(&format!(
                    "is {version}, from before base-quality recalibration"
                )),
                "version {version}: {problem}"
            );
        }
    }

    #[test]
    fn a_run_that_calls_no_copies_and_a_cohort_with_no_samples_are_refused() {
        assert_eq!(refused(|file| file.ploidy = 0).0, "ploidy");
        assert_eq!(
            refused(|file| file.fitted_from.samples.clear()).0,
            "fitted_from.samples"
        );
        assert_eq!(
            refused(|file| file.fitted_from.read_groups.clear()).0,
            "fitted_from.read_groups"
        );
        assert_eq!(
            refused(|file| file.inbreeding.by_sample.clear()).0,
            "inbreeding.by_sample"
        );
    }

    /// **A gap in the read-group ids is refused here rather than at a locus.**
    ///
    /// `RunParameters` indexes the calibration and contamination axes by read-group id, so a gap
    /// drops the highest read group entirely; its symptom is a panic at whichever locus first
    /// carries one of that library's reads, which names a locus and arrives after the pre-pass is
    /// long finished.
    #[test]
    fn a_gap_in_the_read_group_ids_is_refused() {
        let (field, problem) = refused(|file| file.fitted_from.read_groups[1].read_group = 3);
        assert_eq!(field, "fitted_from.read_groups");
        assert!(problem.contains("has no read group 1"), "{problem}");
    }

    /// **A table that does not cover the read-group axis is refused, and that is a hand edit's
    /// failure rather than a writer's.**
    ///
    /// This writer builds all four of these tables from the dense vector itself, so it cannot
    /// produce a gap. A person deleting one row can, and the symptom is silent: the projection
    /// reads these by id, so a missing calibration row does not shift the others — it becomes a
    /// defaulted scale of one, and the file's claim that the library was fitted is gone with no
    /// message. That is spec §5's third row arriving through the back door.
    /// **Every declared read group has a stutter multiplier at every motif length with a slip rate,
    /// once, finite and above zero** (`str_library_stutter.md` §7). A missing row would be read as
    /// a multiplier of one, which a file of format 9 or later does not mean.
    #[test]
    fn a_stutter_multiplier_missing_doubled_or_not_a_multiplier_is_refused() {
        let at = "repeat_tracts.stutter_multiplier_by_read_group";
        let (field, problem) = refused(|file| {
            file.repeat_tracts
                .stutter_multiplier_by_read_group
                .remove(3);
        });
        assert_eq!(field, at);
        assert!(
            problem.contains("no row for read group 1 at motif length 2"),
            "{problem}"
        );
        let (field, _) = refused(|file| {
            let again = file.repeat_tracts.stutter_multiplier_by_read_group[0].clone();
            file.repeat_tracts
                .stutter_multiplier_by_read_group
                .push(again);
        });
        assert_eq!(field, at);
        for impossible in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let (field, _) = refused(|file| {
                file.repeat_tracts.stutter_multiplier_by_read_group[0]
                    .stutter_multiplier
                    .value = impossible;
            });
            assert!(field.starts_with(at), "{impossible}: {field}");
        }
        // A row no lookup reaches: a motif length with no slip rate.
        let (field, _) = refused(|file| {
            let mut stray = file.repeat_tracts.stutter_multiplier_by_read_group[0].clone();
            stray.period = 5;
            file.repeat_tracts
                .stutter_multiplier_by_read_group
                .push(stray);
        });
        assert_eq!(field, format!("{at}[read_group = 0, period = 5]"));
        // The table in a file that says 8 is refused by the version check before the table is
        // looked at (`a_later_formats_key_in_an_older_file_is_refused_by_the_version_first`).
    }

    #[test]
    fn a_table_that_does_not_cover_the_read_groups_is_refused() {
        let (field, problem) = refused(|file| {
            file.base_quality_calibration.by_read_group.remove(1);
        });
        assert_eq!(field, "base_quality_calibration.by_read_group");
        assert!(problem.contains("silently a defaulted one"), "{problem}");

        assert_eq!(
            refused(|file| {
                file.contamination
                    .as_mut()
                    .expect("a table")
                    .by_read_group
                    .remove(2);
            })
            .0,
            "contamination.by_read_group"
        );
        assert_eq!(
            refused(|file| {
                file.sequencing_batches.by_read_group.remove(0);
            })
            .0,
            "sequencing_batches.by_read_group"
        );
        // **The slippage-group declaration is the one read-group table that is *not* dense**,
        // and this is where that is pinned. The writer names a read group there only where the
        // run declared a slippage group for it — a run with no repeat tracts declares none at all
        // — so requiring a cover here refused a file this caller had just written. What is still
        // refused is a row naming a library the identity block does not list.
        accepted(|file| {
            file.repeat_tracts.slippage_group_by_read_group.remove(0);
            // Its multipliers go with it: a read group with no slippage group has none.
            file.repeat_tracts
                .stutter_multiplier_by_read_group
                .retain(|row| row.read_group != 0);
        });
        let (field, problem) = refused(|file| {
            file.repeat_tracts.slippage_group_by_read_group[0].read_group = 9;
        });
        assert_eq!(field, "repeat_tracts.slippage_group_by_read_group");
        assert!(problem.contains("nothing can ever read"), "{problem}");
        let (field, _) = refused(|file| {
            file.repeat_tracts.substitution_rate_by_stratum[0].read_group = 9;
        });
        assert_eq!(field, "repeat_tracts.substitution_rate_by_stratum");

        // **A duplicate is the same defect wearing the right row count**, so the length check
        // cannot catch it and the ordering check has to.
        let (field, problem) = refused(|file| {
            file.base_quality_calibration.by_read_group[2].read_group = 0;
        });
        assert_eq!(field, "base_quality_calibration.by_read_group");
        assert!(problem.contains("repeats one or skips one"), "{problem}");
    }

    /// **A per-sample table that names a sample the file does not declare is refused**, and the
    /// message names the one that differs rather than printing both lists.
    ///
    /// At the top of the committed input range a cohort is 3,000 samples (`CLAUDE.md`), and an
    /// error carrying two 3,000-name lists is not a message.
    #[test]
    fn a_per_sample_table_that_names_a_stranger_is_refused() {
        let (field, problem) = refused(|file| {
            file.inbreeding.by_sample[0].sample = "a plant this run never had".into();
        });
        assert_eq!(field, "inbreeding.by_sample");
        assert!(problem.contains("a plant this run never had"), "{problem}");
        assert!(
            !problem.contains("Ailsa"),
            "and it does not print the whole cohort: {problem}"
        );

        assert_eq!(
            refused(|file| file.sequencing_batches.by_sample.truncate(1)).0,
            "sequencing_batches.by_sample"
        );

        // **A duplicated name surfaces as the missing one**, which is the more useful half: a
        // reader told "TS-1 appears twice" still has to work out whose row was overwritten, where
        // one told the name that vanished can go and look at it.
        let (_, problem) = refused(|file| {
            file.inbreeding.by_sample[1].sample = file.inbreeding.by_sample[0].sample.clone();
        });
        assert!(
            problem.contains("Ailsa"),
            "the name that went missing is the one to report: {problem}"
        );
    }

    /// **A zero multiplier is refused and a multiplier above one is not.**
    ///
    /// Above one is the ordinary case — it says the instrument was optimistic about its own
    /// qualities. Zero multiplies every read's error probability to nothing, which charges the
    /// whole library the error floor from a number that says the fit found no errors at all.
    #[test]
    fn a_calibration_that_would_charge_every_read_the_error_floor_is_refused() {
        let (field, problem) = refused(|file| {
            file.base_quality_calibration.by_read_group[0]
                .error_probability_multiplier
                .value = 0.0;
        });
        assert!(field.ends_with("error_probability_multiplier"), "{field}");
        assert!(problem.contains("error floor"), "{problem}");
        accepted(|file| {
            file.base_quality_calibration.by_read_group[0]
                .error_probability_multiplier
                .value = 4.5;
        });
    }

    /// **The uncontaminated run written longhand is refused** — the first half of what the shape
    /// used to accept.
    ///
    /// Read literally, a table whose every row is unmeasured takes the read likelihood's mixture
    /// path with every fraction zero, where absence takes its plain formula. The two are different
    /// computations over the same reads (spec §5, first row).
    #[test]
    fn a_contamination_table_nobody_was_measured_in_is_refused() {
        let (field, problem) = refused(|file| {
            for row in &mut file
                .contamination
                .as_mut()
                .expect("the fixture has a table")
                .by_read_group
            {
                row.measurement = None;
            }
        });
        assert_eq!(field, "contamination");
        assert!(problem.contains("longhand"), "{problem}");

        assert_eq!(
            refused(|file| file
                .contamination
                .as_mut()
                .expect("a table")
                .by_read_group
                .clear())
            .0,
            "contamination.by_read_group"
        );

        // And absence itself is the legitimate way to say it.
        accepted(|file| file.contamination = None);
    }

    /// **A measurement with no evidence behind it is refused** — the second half.
    ///
    /// Both counts zero is how the *in-memory* view spells *not measured*; this file spells it by
    /// having no `measurement` key. Carried across, it reads back as *measured and found clean*,
    /// and only the counts can tell those two apart.
    #[test]
    fn a_measurement_with_no_evidence_behind_it_is_refused() {
        // **One count zero is refused as well as both**, because the predicate that decides this
        // in memory is a conjunction: `ContaminationView::was_measured` is `markers > 0 && reads
        // > 0`, so its negation is a disjunction. This row is the worse of the two — it says
        // *measured, 3.1 in 100* in the file and reads back as never measured at all.
        let (field, problem) = refused(|file| {
            file.contamination.as_mut().expect("a table").by_read_group[0].measurement =
                Some(ContaminationMeasurement {
                    share_of_reads_from_another_sample: 0.031,
                    markers_with_reads: 0,
                    reads_on_markers: 90_233,
                    fitted_from_reads_of: ContaminationFittedFrom::ThisReadGroupsOwnReads,
                });
        });
        assert!(field.ends_with(".measurement"), "{field}");
        assert!(problem.contains("markers_with_reads 0"), "{problem}");

        // **And a share of exactly one is refused here rather than panicking later.**
        // `FrozenContamination::new` asserts a half-open `[0, 1)` — "a whole library of another
        // individual's DNA is not a sample of this one" — several frames after this point, in a
        // message about a read group rather than about a file.
        let (field, problem) = refused(|file| {
            file.contamination.as_mut().expect("a table").by_read_group[0]
                .measurement
                .as_mut()
                .expect("read group 0 was measured")
                .share_of_reads_from_another_sample = 1.0;
        });
        assert!(
            field.ends_with("share_of_reads_from_another_sample"),
            "{field}"
        );
        assert!(problem.contains("below one"), "{problem}");

        let (field, problem) = refused(|file| {
            file.contamination.as_mut().expect("a table").by_read_group[0].measurement =
                Some(ContaminationMeasurement {
                    share_of_reads_from_another_sample: 0.0,
                    markers_with_reads: 0,
                    reads_on_markers: 0,
                    fitted_from_reads_of: ContaminationFittedFrom::ThisReadGroupsOwnReads,
                });
        });
        assert!(field.ends_with(".measurement"), "{field}");
        assert!(
            problem.contains("evidence of not being measured"),
            "{problem}"
        );

        // **Measured and found clean stays legitimate**, which is the distinction being kept: a
        // zero share with counts behind it is a real answer about a real library.
        accepted(|file| {
            file.contamination.as_mut().expect("a table").by_read_group[0].measurement =
                Some(ContaminationMeasurement {
                    share_of_reads_from_another_sample: 0.0,
                    markers_with_reads: 2903,
                    reads_on_markers: 64118,
                    fitted_from_reads_of: ContaminationFittedFrom::ThisReadGroupsOwnReads,
                });
        });
    }

    #[test]
    fn an_inbreeding_coefficient_outside_its_range_is_refused() {
        for value in [1.7, 1.0, -0.1] {
            let (field, problem) =
                refused(|file| file.inbreeding.by_sample[0].inbreeding_coefficient.value = value);
            assert!(field.ends_with("inbreeding_coefficient"), "{field}");
            assert!(
                problem.contains("strictly below one"),
                "at {value}: {problem}"
            );
        }
        accepted(|file| file.inbreeding.by_sample[0].inbreeding_coefficient.value = 0.999);
    }

    /// **A cohort with no variation at all is a real answer and is not refused.**
    ///
    /// Spec §3.6: an alternative total of exactly zero is a fully invariant cohort, and the
    /// flooring belongs to the per-locus expansion rather than here. A `validate` that required
    /// both concentrations positive would refuse it.
    #[test]
    fn the_priors_two_concentrations_are_checked_without_flooring_the_invariant_cohort() {
        accepted(|file| {
            file.ordinary_site_prior.alternative_concentration_total = 0.0;
            file.ordinary_site_prior.rung = SeedRung::ZeroDiversity;
        });
        assert!(
            refused(|file| file.ordinary_site_prior.alternative_concentration_total = -1.0)
                .1
                .contains("not negative")
        );
        assert!(
            refused(|file| file.ordinary_site_prior.reference_concentration = 0.0)
                .0
                .ends_with("reference_concentration")
        );
    }

    #[test]
    fn a_slippage_number_outside_its_range_is_refused() {
        let (field, _) = refused(|file| {
            file.repeat_tracts.slippage_by_stratum_and_group[0].share_of_reads_that_slip = 1.4
        });
        assert!(field.ends_with("share_of_reads_that_slip"), "{field}");
        let (field, _) = refused(|file| {
            file.repeat_tracts.slippage_by_stratum_and_group[0].shorter_share = -0.2
        });
        assert!(field.ends_with("shorter_share"), "{field}");
        let (field, problem) =
            refused(|file| file.repeat_tracts.slippage_by_stratum_and_group[0].fall_off = -0.1);
        assert!(field.ends_with("fall_off"), "{field}");
        assert!(problem.contains("not negative"), "{problem}");
    }

    /// **A penalised curve's strength is finite and above zero**, the level's and each share's.
    /// The fixture's row on penalised curves carries an own-fit error beside all three of its
    /// numbers, and the fixture is accepted (`the_file_a_run_writes_is_accepted`), so those errors
    /// are too.
    #[test]
    fn a_penalised_strength_that_is_not_above_zero_is_refused() {
        fn the_row(file: &mut ParametersFile) -> &mut super::super::SlippageRow {
            &mut file.repeat_tracts.slippage_by_stratum_and_group[THE_ROW_ON_PENALISED_CURVES]
        }
        fn its_strength(smoothing: &mut ShareSmoothing) -> &mut f64 {
            let ShareSmoothing::PenalisedCurve { strength, .. } = smoothing else {
                panic!("that row's shares are on penalised curves");
            };
            strength
        }
        for strength in [0.0, -2.5, f64::NAN, f64::INFINITY] {
            let (field, problem) = refused(|file| {
                let LevelSmoothing::PenalisedCurve {
                    strength: written, ..
                } = &mut the_row(file).share_of_reads_that_slip_origin.smoothing
                else {
                    panic!("that row's level is on a penalised curve");
                };
                *written = strength;
            });
            assert!(
                field.ends_with(
                    "share_of_reads_that_slip_origin.smoothing.penalised_curve.strength"
                ),
                "{field}"
            );
            if strength.is_finite() {
                assert!(problem.contains("above zero"), "{problem}");
            }
        }
        let (field, _) = refused(|file| {
            *its_strength(
                &mut the_row(file)
                    .shorter_share_and_fall_off_origin
                    .as_mut()
                    .expect("that row records its shares' origin")
                    .shorter_share_smoothing,
            ) = 0.0;
        });
        assert!(
            field.ends_with("shorter_share_smoothing.penalised_curve.strength"),
            "{field}"
        );
        let (field, _) = refused(|file| {
            *its_strength(
                &mut the_row(file)
                    .shorter_share_and_fall_off_origin
                    .as_mut()
                    .expect("that row records its shares' origin")
                    .fall_off_smoothing,
            ) = -1.0;
        });
        assert!(
            field.ends_with("fall_off_smoothing.penalised_curve.strength"),
            "{field}"
        );
    }

    /// **A slipped-read count that is not a number is refused**, though no score reads it: a run
    /// that reports what stood behind a number should not report `nan` reads.
    #[test]
    fn a_slipped_read_count_that_is_not_a_number_is_refused() {
        let (field, problem) = refused(|file| {
            file.repeat_tracts.slippage_by_stratum_and_group[THE_ROW_WITH_ONE_OWN_FIT_ERROR]
                .share_of_reads_that_slip_origin
                .expected_slipped_reads = Some(f64::NAN);
        });
        assert!(
            field.ends_with("share_of_reads_that_slip_origin.expected_slipped_reads"),
            "{field}"
        );
        assert!(problem.contains("not a number"), "{problem}");
    }

    /// **`fall_off` is not bounded above, and that is a decision rather than an oversight.**
    ///
    /// Neither this file's shape nor the fit that produces it documents an upper bound for it.
    /// A value above one would say a two-repeat slip is likelier than a one-repeat slip, which is
    /// implausible — but nothing has established it is impossible, and refusing a fit nobody has
    /// bounded would reject real data to enforce a guess.
    #[test]
    fn a_fall_off_above_one_is_accepted_because_nothing_documents_a_bound() {
        accepted(|file| file.repeat_tracts.slippage_by_stratum_and_group[0].fall_off = 1.5);
    }

    /// **An allele length variation that is not a distribution over an odd span is refused.**
    ///
    /// The array runs from `-span` to `+span` in whole repeats, so the middle entry *is* the
    /// reference length. An even count has no middle; fewer than three cannot express a slip in
    /// both directions; and shares that do not sum to one are not a distribution — which is what
    /// a person who edits one share and does not rebalance the rest produces.
    #[test]
    fn an_allele_length_variation_that_is_not_a_distribution_is_refused() {
        // **Even and long enough**, which is what tests the parity rule rather than the length
        // rule. A two-share spectrum is refused either way — it is also below three — so a
        // fixture of two would leave a reader believing the parity check is exercised when
        // deleting it changes nothing. Measured: with `[0.5, 0.5]` here, removing the parity
        // clause left all 100 tests green.
        let (field, problem) = refused(|file| {
            file.repeat_tracts.allele_length_variation_by_stratum[0]
                .share_of_chromosomes_by_repeat_offset = vec![0.25, 0.25, 0.25, 0.25];
        });
        assert!(
            field.ends_with("share_of_chromosomes_by_repeat_offset"),
            "{field}"
        );
        assert!(problem.contains("odd and at least three"), "{problem}");

        // And the short case, which is the other half of the same rule.
        let (_, problem) = refused(|file| {
            file.repeat_tracts.allele_length_variation_by_stratum[0]
                .share_of_chromosomes_by_repeat_offset = vec![0.5, 0.5];
        });
        assert!(problem.contains("odd and at least three"), "{problem}");

        let (_, problem) = refused(|file| {
            file.repeat_tracts.allele_length_variation_by_stratum[0]
                .share_of_chromosomes_by_repeat_offset = vec![1.0];
        });
        assert!(problem.contains("odd and at least three"), "{problem}");

        let (_, problem) = refused(|file| {
            file.repeat_tracts.allele_length_variation_by_stratum[0]
                .share_of_chromosomes_by_repeat_offset = vec![0.1, 0.9, 0.1];
        });
        assert!(problem.contains("sums to"), "{problem}");

        let (field, _) = refused(|file| {
            file.repeat_tracts.allele_length_variation_by_period[0]
                .share_of_chromosomes_by_repeat_offset = vec![0.2, 0.2, 0.2];
        });
        assert!(
            field.starts_with("repeat_tracts.allele_length_variation_by_period"),
            "{field}"
        );
    }

    /// **The fallback is a between-locus share**: strictly between 0 and 1, and not so close to
    /// 0 that the concentration calling holds it as overflows. A row's F is checked as the file
    /// is read (`between_locus_share.rs`), so only the fallback, a bare number, is checked here.
    #[test]
    fn a_fallback_that_is_not_a_between_locus_share_is_refused() {
        for value in [0.0, 1.0, 1.5, -0.2, 1e-320] {
            let (field, problem) = refused(|file| {
                file.repeat_tracts.fallback_between_locus_share.value = value;
            });
            assert_eq!(field, "repeat_tracts.fallback_between_locus_share");
            assert!(
                problem.contains("strictly between 0 and 1"),
                "at {value}: {problem}"
            );
        }
        accepted(|file| file.repeat_tracts.fallback_between_locus_share.value = 0.999);
    }

    /// **A fallback that is not an F is refused for that, whatever its warrant says.** A
    /// `defaulted` 0 was once refused with "change the warrant to `supplied`", and following
    /// that advice only exposed the second refusal. A NaN is refused before either, as not a
    /// number.
    #[test]
    fn a_defaulted_fallback_that_is_not_an_f_is_refused_as_not_an_f() {
        for (value, expected) in [
            (0.0, "strictly between 0 and 1"),
            (f64::NAN, "is not a number"),
        ] {
            let (field, problem) = refused(|file| {
                file.repeat_tracts.fallback_between_locus_share = WarrantedValue {
                    value,
                    warrant: Warrant::Defaulted,
                    observations: None,
                    standard_error: None,
                };
            });
            assert_eq!(field, "repeat_tracts.fallback_between_locus_share");
            assert!(problem.contains(expected), "at {value}: {problem}");
            assert!(!problem.contains("`supplied`"), "at {value}: {problem}");
        }
    }

    /// **A row's F error is a standard error of the F beside it**: not on a row with no F, not
    /// zero or negative, and not so large against a small F that the concentration's error the
    /// run holds, `error / F²`, is infinite.
    #[test]
    fn a_between_locus_share_error_that_is_not_an_error_of_the_share_is_refused() {
        let (field, problem) = refused(|file| {
            file.repeat_tracts.allele_length_variation_by_stratum[0].between_locus_share = None;
            // With no F in any stratum the fallback cannot be a median of them.
            file.repeat_tracts.fallback_between_locus_share.warrant = Warrant::Supplied;
            if let Some(with_own_shares) = &mut file
                .repeat_tracts
                .fallback_between_locus_share_with_own_shares
            {
                with_own_shares.warrant = Warrant::Supplied;
            }
        });
        assert!(
            field.ends_with("between_locus_share_standard_error"),
            "{field}"
        );
        assert!(problem.contains("no `between_locus_share`"), "{problem}");

        for error in [0.0, -0.01, f64::NAN] {
            let (field, _) = refused(|file| {
                file.repeat_tracts.allele_length_variation_by_stratum[0]
                    .between_locus_share_standard_error = Some(error);
            });
            assert!(
                field.ends_with("between_locus_share_standard_error"),
                "at {error}: {field}"
            );
        }

        let (_, problem) = refused(|file| {
            let row = &mut file.repeat_tracts.allele_length_variation_by_stratum[0];
            row.between_locus_share = BetweenLocusShare::new(1e-200);
            row.between_locus_share_standard_error = Some(0.1);
        });
        assert!(problem.contains("past the largest number"), "{problem}");

        // **A row with no F and no error is accepted**: it is what a one-sample run writes.
        accepted(|file| {
            let row = &mut file.repeat_tracts.allele_length_variation_by_stratum[0];
            row.between_locus_share = None;
            row.between_locus_share_standard_error = None;
            // With no F in any stratum the fallback cannot be a median of them.
            file.repeat_tracts.fallback_between_locus_share.warrant = Warrant::Supplied;
            if let Some(with_own_shares) = &mut file
                .repeat_tracts
                .fallback_between_locus_share_with_own_shares
            {
                with_own_shares.warrant = Warrant::Supplied;
            }
        });
    }

    /// **A period's pool with no F is refused**: nothing writes one, and calling has a rung for a
    /// stratum's own shares held at the fallback but none for a pooled shape held there
    /// (`doc/devel/ng/spec/str_fit_to_calling.md` §3.4).
    #[test]
    fn a_periods_pool_with_no_between_locus_share_is_refused() {
        let (field, problem) = refused(|file| {
            file.repeat_tracts.allele_length_variation_by_period[0].between_locus_share = None;
        });
        assert_eq!(
            field,
            "repeat_tracts.allele_length_variation_by_period[period = 2].between_locus_share"
        );
        assert!(problem.contains("is missing"), "{problem}");
    }

    /// **A normalised spectrum sits inside the tolerance and a hand edit outside it, with six
    /// orders of magnitude of daylight on each side.**
    ///
    /// The fixture's own three-offset spectra sum to **exactly** one, so they do not exercise this
    /// at all — an earlier version of this comment claimed they missed by one unit in the last
    /// place, and that was recalled rather than measured. What does exercise it is a spectrum over
    /// many offsets, where the fit's own division and addition leave a residue.
    #[test]
    fn the_tolerance_admits_a_normalised_spectrum_and_not_an_edit() {
        fn normalised(offsets: usize) -> Vec<f64> {
            let middle = offsets / 2;
            let raw: Vec<f64> = (0..offsets)
                .map(|at| float::powi(0.6, (at as i32 - middle as i32).abs()))
                .collect();
            let total: f64 = raw.iter().sum();
            raw.iter().map(|share| share / total).collect()
        }

        let mut worst: f64 = 0.0;
        for offsets in [3, 5, 9, 21, 41, 101] {
            let total: f64 = normalised(offsets).iter().sum();
            worst = worst.max((total - 1.0).abs());
        }
        assert!(
            worst < SHARES_MAY_MISS_ONE_BY / 1e6,
            "a normalised spectrum misses one by at most {worst:e}, which should sit a million \
             times inside the tolerance of {SHARES_MAY_MISS_ONE_BY:e}"
        );

        // The smallest edit a person makes to a share — a hundredth — is as far outside.
        let edited: f64 = [0.1, 0.81, 0.1].iter().sum();
        assert!(
            (edited - 1.0).abs() > SHARES_MAY_MISS_ONE_BY * 1e6,
            "and a hundredth moves the sum by {:e}",
            (edited - 1.0).abs()
        );
    }

    #[test]
    fn a_substitution_rate_that_is_not_a_probability_is_refused() {
        let (field, _) = refused(|file| {
            file.repeat_tracts.substitution_rate_by_stratum[0]
                .rate
                .value = 1.2
        });
        assert!(field.ends_with(".rate"), "{field}");
        assert!(
            refused(|file| file.stated_constants.repeat_tract_outlier_weight.value = 2.0)
                .0
                .ends_with("repeat_tract_outlier_weight")
        );
        // **And both ends of its range, which no other share in this file refuses.** The scoring
        // row asserts `0 < weight < 1`, so a zero or a one that got past here would panic at
        // whichever repeat tract came first, naming a locus rather than the file. It is also the
        // one number spec §3.8 invites a person to edit, so the ends are what a typo reaches.
        for edge in [0.0, 1.0] {
            let (field, problem) =
                refused(|file| file.stated_constants.repeat_tract_outlier_weight.value = edge);
            assert!(field.ends_with("repeat_tract_outlier_weight"), "{field}");
            assert!(
                problem.contains("strictly inside zero and one"),
                "{problem}"
            );
        }
        // A weight the scorer would accept is accepted.
        accepted(|file| {
            file.stated_constants.repeat_tract_outlier_weight = WarrantedValue {
                value: 0.5,
                warrant: Warrant::Supplied,
                observations: None,
                standard_error: None,
            };
        });
    }

    /// **The outlier weight is the one key held to two of the four warrants, and the state
    /// worth catching is an edited number under a `defaulted` label.**
    ///
    /// Nothing fits this number (spec §3.8), so `fitted_here` and `borrowed` are claims about
    /// it no run could make and the shape it projects onto has nowhere to put them. The third
    /// refusal is the one a person reaches: spec §1.2 goal 3 invites them to copy the file
    /// their run wrote and change one line, and the line they change is the number — leaving
    /// `warrant = "defaulted"`, which then says the run inherited a constant it did not.
    #[test]
    fn an_outlier_weight_whose_warrant_no_run_could_mean_is_refused() {
        for unfittable in [Warrant::FittedHere, Warrant::Borrowed] {
            let (field, problem) = refused(|file| {
                file.stated_constants.repeat_tract_outlier_weight.warrant = unfittable;
            });
            assert!(field.ends_with("repeat_tract_outlier_weight"), "{field}");
            assert!(problem.contains("nothing fits this number"), "{problem}");
        }

        // **Derived from the constant, never written out.** A literal here would silently stop
        // testing anything the day somebody set the default to that literal — which is exactly
        // what happened when the default moved from 0.01 to 0.05 on 2026-09-03.
        let (field, problem) = refused(|file| {
            file.stated_constants.repeat_tract_outlier_weight.value = DEFAULT_OUTLIER_WEIGHT * 2.0;
        });
        assert!(field.ends_with("repeat_tract_outlier_weight"), "{field}");
        assert!(
            problem.contains("change the warrant beside it to `supplied`"),
            "an edited number under a defaulted warrant is told what to change: {problem}"
        );

        // The two states a run can mean are both accepted: the constant it inherited, and a
        // number somebody wrote in.
        accepted(|file| {
            file.stated_constants.repeat_tract_outlier_weight = WarrantedValue {
                value: DEFAULT_OUTLIER_WEIGHT,
                warrant: Warrant::Defaulted,
                observations: None,
                standard_error: None,
            };
        });
        accepted(|file| {
            file.stated_constants.repeat_tract_outlier_weight = WarrantedValue {
                value: 0.05,
                warrant: Warrant::Supplied,
                observations: None,
                standard_error: None,
            };
        });
        assert!(
            refused(|file| file.repeat_tracts.fallback_between_locus_share.value = 0.0)
                .0
                .ends_with("fallback_between_locus_share")
        );
    }

    /// **A count at exactly the largest integer TOML holds is the writer's saturation marker.**
    ///
    /// A `u64` above `2^63 − 1` was measured to give three different answers from three
    /// readers, so every integer this writer emits saturates rather than emitting one nobody
    /// agrees on. A count arriving back at exactly that value is a number the writer knows it
    /// lost; read as evidence it would put 9.2 quintillion reads into a run's report.
    #[test]
    fn an_evidence_count_at_the_saturation_marker_is_refused() {
        let saturated = i64::MAX as u64;
        let (field, problem) = refused(|file| {
            file.inbreeding.by_sample[0]
                .inbreeding_coefficient
                .observations = Some(EvidenceCount::CoveredPositions(saturated));
        });
        assert!(field.ends_with("observations.covered_positions"), "{field}");
        assert!(problem.contains("saturates"), "{problem}");

        let (field, _) = refused(|file| {
            file.base_quality_calibration.by_read_group[0]
                .error_probability_multiplier
                .observations = Some(EvidenceCount::Reads(saturated));
        });
        assert!(field.ends_with("observations.reads"), "{field}");

        let (field, _) = refused(|file| {
            file.repeat_tracts.substitution_rate_by_stratum[0]
                .rate
                .observations = Some(EvidenceCount::BasesCompared(saturated));
        });
        assert!(field.ends_with("observations.bases_compared"), "{field}");

        // One below it is a legitimate, if enormous, count.
        accepted(|file| {
            file.inbreeding.by_sample[0]
                .inbreeding_coefficient
                .observations = Some(EvidenceCount::CoveredPositions(saturated - 1));
        });
    }

    /// **A contamination measurement's counts carry the same marker**, and they are not
    /// `EvidenceCount`s, so they need their own check.
    #[test]
    fn a_contamination_count_at_the_saturation_marker_is_refused() {
        let (field, problem) = refused(|file| {
            file.contamination.as_mut().expect("a table").by_read_group[0]
                .measurement
                .as_mut()
                .expect("read group 0 was measured")
                .reads_on_markers = i64::MAX as u64;
        });
        assert!(field.ends_with("measurement.reads_on_markers"), "{field}");
        assert!(problem.contains("saturation marker"), "{problem}");
    }

    /// **A value that is not a number is reported as not a number**, not as out of range.
    ///
    /// `NaN` fails every comparison, so a range test written as `!(0.0..=1.0).contains(&value)`
    /// calls it *outside [0, 1]* — which sends a reader looking through their file for a number
    /// that is out of range, and every number they find is in range.
    #[test]
    fn a_value_that_is_not_a_number_says_so_rather_than_reporting_a_range() {
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let (_, problem) =
                refused(|file| file.inbreeding.by_sample[0].inbreeding_coefficient.value = value);
            assert!(
                problem.contains("not a number a score can be computed from"),
                "at {value}: {problem}"
            );
            assert!(
                !problem.contains("strictly below one"),
                "and it does not claim a range instead: {problem}"
            );
        }
    }

    /// **Every refusal names a path that occurs in the file it refuses.**
    ///
    /// A path a reader cannot find is worse than no path: it sends them looking. This walks the
    /// refusals whose field is a literal key rather than an indexed row and checks each appears
    /// in the written text.
    #[test]
    fn every_refusal_names_a_key_the_file_actually_contains() {
        let text = a_file_using_every_shape().to_toml();
        for (field, _) in [
            refused(|file| file.ploidy = 0),
            refused(|file| file.fitted_from.samples.clear()),
            refused(|file| file.fitted_from.read_groups.clear()),
            refused(|file| file.inbreeding.by_sample.clear()),
            refused(|file| file.ordinary_site_prior.reference_concentration = 0.0),
            refused(|file| file.repeat_tracts.fallback_between_locus_share.value = 0.0),
            refused(|file| file.stated_constants.repeat_tract_outlier_weight.value = 2.0),
            refused(|file| file.format_version = 16),
            refused(|file| {
                file.snp_indel_fit
                    .as_mut()
                    .expect("in the fixture")
                    .mismapped_share = f64::NAN
            }),
            // **The nested paths, which are what an earlier version of this test could not
            // see.** It compared only the last segment, so a refusal that named the row's
            // `shorter_share` where the key is `shorter_share_smoothing` passed on the strength
            // of its final segment — and `shorter_share` is a real sibling key of that same row,
            // holding a perfectly good number. A path that names a healthy key is worse than one
            // that names nothing, because the reader stops there.
            refused(|file| {
                let shares = file.repeat_tracts.slippage_by_stratum_and_group
                    [THE_ROW_ON_PENALISED_CURVES]
                    .shorter_share_and_fall_off_origin
                    .as_mut()
                    .expect("that row records its shares' origin");
                if let ShareSmoothing::PenalisedCurve { strength, .. } =
                    &mut shares.shorter_share_smoothing
                {
                    *strength = -0.5;
                } else {
                    panic!("that row's shorter share is on a penalised curve");
                }
            }),
            refused(|file| {
                if let LevelSmoothing::PenalisedCurve { strength, .. } = &mut file
                    .repeat_tracts
                    .slippage_by_stratum_and_group[THE_ROW_ON_PENALISED_CURVES]
                    .share_of_reads_that_slip_origin
                    .smoothing
                {
                    *strength = 0.0;
                } else {
                    panic!("that row's level is on a penalised curve");
                }
            }),
        ] {
            // **Every segment, not just the last.** A dotted path is only as good as its
            // weakest link, and the segments that carry a row index are checked as their key
            // name — `by_read_group[0]` against `by_read_group` — because the file writes its
            // rows as inline tables inside an array and has no literal index anywhere.
            for segment in field.split('.') {
                let key = segment.split(['[', '(']).next().unwrap_or(segment);
                if key.is_empty() {
                    continue;
                }
                assert!(
                    text.contains(key),
                    "the refusal names {field}, whose segment {key} is not a key in the file"
                );
            }
        }
    }

    /// The fixture's misread row for read group 1 at table entry `index`.
    fn misread_row(
        file: &mut ParametersFile,
        index: usize,
    ) -> &mut super::super::MisreadAfterRunRow {
        &mut file
            .misread_after_runs
            .as_mut()
            .expect("the fixture carries the misread table")
            .entries[index]
    }

    /// **A misread row's standard error is checked by `validate`**, as every other table's is.
    ///
    /// `estimate-parameters` checks the file it writes with `validate` alone, so a check that
    /// lives only in the projection is one its self-check never runs. A NaN error here used to
    /// pass both: the projection checked the excess and never looked at its error.
    #[test]
    fn a_misread_excess_whose_standard_error_is_not_a_number_is_refused() {
        let (field, _) = refused(|file| {
            misread_row(file, 0).other_wrong.standard_error = Some(f64::NAN);
        });
        assert!(
            field.starts_with("misread_after_runs.entries[read_group = 1, ")
                && field.ends_with(".other_wrong.standard_error"),
            "{field}"
        );
    }

    /// **A misread row naming no entry of the table is refused by `validate`**, with the path the
    /// projection used to name, rather than only when a run reads the file.
    #[test]
    fn a_misread_row_naming_no_entry_of_the_table_is_refused() {
        let (field, problem) = refused(|file| {
            misread_row(file, 0).shortest_run = 999;
        });
        assert!(field.starts_with("misread_after_runs.entries["), "{field}");
        assert!(problem.contains("not an entry"), "{problem}");
    }

    /// **And a read group missing an entry is refused by `validate`**, naming the read group.
    #[test]
    fn a_read_group_missing_a_misread_entry_is_refused() {
        let (field, problem) = refused(|file| {
            file.misread_after_runs
                .as_mut()
                .expect("the fixture carries the misread table")
                .entries
                .pop();
        });
        assert_eq!(field, "misread_after_runs.entries[read_group = 1]");
        assert!(problem.contains("lacks 1 of"), "{problem}");
    }

    /// **A standard error of zero beside an excess of zero is accepted in this table.**
    ///
    /// It is what the fit writes for every further-on entry's `as_the_run`: no read counts there,
    /// so both rates are 0 and their binomial error is exactly 0. Holding the table to the
    /// "above zero" rule of other tables would make `estimate-parameters` refuse its own output.
    #[test]
    fn a_misread_standard_error_of_zero_is_accepted() {
        accepted(|file| {
            let further_on = file
                .misread_after_runs
                .as_ref()
                .expect("the fixture carries the misread table")
                .entries
                .iter()
                .position(|row| row.base == super::super::MisreadBase::FurtherOn)
                .expect("a further-on row");
            let row = misread_row(file, further_on);
            row.as_the_run = WarrantedValue {
                value: 0.0,
                warrant: Warrant::FittedHere,
                observations: Some(EvidenceCount::Reads(612_222)),
                standard_error: Some(0.0),
            };
        });
    }

    /// **A warrant of `supplied` is not itself grounds for refusal.**
    ///
    /// Spec §1.2 goal 3 is a person editing one line, and the file's own header tells them to mark
    /// what they changed as `supplied`. A `validate` that treated a hand-typed number as suspect
    /// would refuse the file the instructions produce.
    #[test]
    fn a_hand_edited_value_marked_supplied_is_accepted() {
        accepted(|file| {
            file.base_quality_calibration.by_read_group[0].error_probability_multiplier =
                WarrantedValue {
                    value: 1.4,
                    warrant: Warrant::Supplied,
                    observations: None,
                    standard_error: None,
                };
        });
    }

    /// **`[population_structure]`**: one group with no rows, or one row a sample of whole shares.
    #[test]
    fn a_population_structure_is_one_group_or_shares_of_every_sample() {
        use super::super::{MembershipRow, PopulationStructure};
        accepted(|file| {
            file.population_structure = Some(PopulationStructure {
                groups: 1,
                reason: Some("no axis of variation stands above the noise".into()),
                markers: Some(4_900),
                eigenvalues_over_noise_edge: vec![0.75, 0.5],
                ..PopulationStructure::default()
            });
        });
        accepted(|file| file.population_structure = None);

        let (field, _) = refused(|file| {
            file.population_structure = Some(PopulationStructure {
                groups: 1,
                by_sample: vec![MembershipRow {
                    sample: "TS-1".into(),
                    membership: vec![1.0],
                }],
                ..PopulationStructure::default()
            });
        });
        assert_eq!(field, "population_structure.by_sample");
        let (field, _) = refused(|file| {
            file.population_structure.as_mut().expect("fixture").groups = 0;
        });
        assert_eq!(field, "population_structure.groups");
        let (field, _) = refused(|file| {
            file.population_structure
                .as_mut()
                .expect("fixture")
                .by_sample
                .pop();
        });
        assert_eq!(field, "population_structure.by_sample");
        let (field, problem) = refused(|file| {
            file.population_structure
                .as_mut()
                .expect("fixture")
                .by_sample[0]
                .membership = vec![0.5, 0.4];
        });
        assert!(field.ends_with(".membership"), "{field}");
        assert!(problem.contains("sums to"), "{problem}");
        let (_, problem) = refused(|file| {
            file.population_structure
                .as_mut()
                .expect("fixture")
                .by_sample[0]
                .membership = vec![0.5, 0.25, 0.25];
        });
        assert!(problem.contains("2 groups"), "{problem}");
        let (_, problem) = refused(|file| {
            file.population_structure
                .as_mut()
                .expect("fixture")
                .by_sample[0]
                .membership = vec![1.5, -0.5];
        });
        assert!(problem.contains("a fraction"), "{problem}");
        // **A split carries one F_ST a pair**, which the exact posterior reads.
        let (field, problem) = refused(|file| {
            file.population_structure
                .as_mut()
                .expect("fixture")
                .fst_between_groups
                .clear();
        });
        assert_eq!(field, "population_structure.fst_between_groups");
        assert!(problem.contains("1 pairs"), "{problem}");
        let (_, problem) = refused(|file| {
            file.population_structure
                .as_mut()
                .expect("fixture")
                .fst_between_groups = vec![1.2];
        });
        assert!(problem.contains("a fraction"), "{problem}");
        // A file stamped 10 that carries the section is refused, at its version first: every
        // file before format 12 predates base-quality recalibration.
        let (field, _) = refused(|file| file.format_version = 10);
        assert_eq!(field, "format_version");
    }
}
