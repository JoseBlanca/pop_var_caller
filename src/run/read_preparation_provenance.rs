//! **How a walk prepared its reads, written into its psp header**, and the key prefix a calling
//! run uses to pick those entries back out (spec `run_streaming.md` §6.1).
//!
//! A psp holds reads after they were prepared: a part of a read the shift check judged misplaced
//! has had its base qualities lowered, a read end that stopped inside an indel has been re-read,
//! two overlapping mates have become one read. None of that is undone or repeated at calling, so
//! the settings those steps ran with are part of what the file is. Until 2026-12-24 nothing in
//! the file said what they were, and two of the defaults moved within one week with no change of
//! format number: a cohort of files written before and after was called as one, with nothing
//! said (review `psp_route_2026-12-23.md` §1).
//!
//! **The values in force are recorded, not the variables that were set.** Every setting here is a
//! `PVC_*` research switch with a default. Recording the resolved value means a default that
//! moves is recorded without anyone having to remember it.
//!
//! **Recorded, compared by the run report, refused over by nothing**: the same treatment as the
//! read filters ([`read_filter_provenance`](super::read_filter_provenance)), in the same
//! `[writer.parameters]` table, under a prefix of their own.

use std::path::Path;

use crate::locus_generation::pileup::{MateOverlapRule, PileupGeneratorConfig};
use crate::psp::{Header, ParameterValue};
use crate::read::indel_read_end::IndelReadEndSetting;
use crate::read::misplacement::ReadStray;

/// **The prefix every read-preparation key begins with**, so a reader can pick the whole family
/// out of a header another build wrote, including a key that build had and this one does not.
pub const READ_PREPARATION_PROVENANCE_PREFIX: &str = "read-preparation-";

#[cfg(test)]
/// Every key [`ReadPreparation::parameters`] writes. All of them are written by every walk.
pub const READ_PREPARATION_PROVENANCE_KEYS: [&str; 12] = [
    "read-preparation-indel-read-end",
    "read-preparation-mate-overlap",
    "read-preparation-shift-check-prior-phred",
    "read-preparation-shift-check-reach-bp",
    "read-preparation-shift-check-min-moved-bp",
    "read-preparation-clip-mismatches",
    "read-preparation-reference-at-homozygous-variants",
    "read-preparation-clipped-snp-evidence",
    "read-preparation-clipped-snp-min-matching-bases",
    "read-preparation-clipped-snp-ends",
    "read-preparation-partial-read-rescore-min-indel-bp",
    "read-preparation-own-variant-positions",
];

/// How a setting that is switched off is spelled: a value, as for the read filters, because an
/// absent key means "this file does not record it", which is another fact.
const OFF: &str = "off";

/// **Every setting that changes what a walk writes into a psp and that no option of the command
/// line sets**, by the value the walk ran with.
///
/// One field a switch of `src/cli/environment_switches.rs` that acts while reads are collected.
/// The switches left out are those recorded elsewhere in the header (`PVC_MIN_MAPQ`, as
/// `read-filter-min-mapq`; `PVC_READ_STRAY`, as `read-stray`), `PVC_FAST_COLUMN`, which chooses
/// between two routes to the same records, and the ones that write a side file and change no
/// record.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ReadPreparation {
    /// `PVC_INDEL_READ_END`: whether a read end that stops inside an indel is re-read while
    /// reads are collected, and whether calling re-reads a spelling one base apart.
    pub indel_read_end: IndelReadEndSetting,
    /// `PVC_MATE_OVERLAP`: how the two reads of a pair are counted where they overlap.
    pub mate_overlap: MateOverlapRule,
    /// `PVC_SHIFT_PRIOR_PHRED`: the shift check's prior that a part of a read belongs some
    /// bases along, in Phred. `None` where the check is off.
    pub shift_check_prior_phred: Option<f64>,
    /// `PVC_SHIFT_REACH`: how many bases to either side the shift check looks.
    pub shift_check_reach_bp: i64,
    /// `PVC_SHIFT_MIN_SPAN`: the fewest aligned bases of a part the shift check may move.
    pub shift_check_min_moved_bp: usize,
    /// `PVC_CLIP_MISMATCH`, as the switch spells it (`off`, `on`, `confirmed`): whether the
    /// mismatches inside a read's soft clips count among its unexplained differences.
    pub clip_mismatches: &'static str,
    /// `PVC_MISPLACE_REF_AT_HOM`, or the misplacement model's own answer where the switch is
    /// unset: whether a read's reference bases at its column's homozygous variants count among
    /// its unexplained differences.
    pub reference_at_homozygous_variants: bool,
    /// `PVC_SOFTCLIP`, `PVC_SOFTCLIP_MIN_MATCH` and `PVC_SOFTCLIP_ENDS`: whether soft-clipped
    /// bases give SNP evidence, and under which conditions. `None` where they give none.
    pub clipped_snp_evidence: Option<ClippedSnpEvidence>,
    /// `PVC_EXP_PARTIAL`: the shortest indel whose partial reads are re-scored with their
    /// soft-clipped bases. `None` where none is.
    pub partial_read_rescore_min_indel_bp: Option<u32>,
    /// `PVC_FINGERPRINT_OWN`: how many positions the research list of the sample's own variants
    /// held. `None` without a list, which is every run but a research one.
    pub own_variant_positions: Option<usize>,
}

/// The conditions under which soft-clipped bases give SNP evidence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ClippedSnpEvidence {
    /// Whether an aligned read of the sample must also show the reference base; not under
    /// `PVC_SOFTCLIP=capped`.
    pub needs_reference_read: bool,
    /// The fewest clipped bases, besides the one at the locus, that must match the reference.
    pub min_matching_bases: usize,
    /// Whether only a clip at the read's 5′ end is used.
    pub five_prime_only: bool,
}

impl ReadPreparation {
    /// **The settings this process prepares reads with**, each from where the walk itself takes
    /// it: the generator's settings for the two rules they hold, and for the rest the switch's
    /// own accessor, which reads the environment once a process and so answers here what it
    /// answers the walk.
    ///
    /// # Panics
    /// Where a switch holds a value it does not take. The command line refuses those before
    /// anything runs (`cli::environment_switches::check`).
    #[must_use]
    pub(crate) fn in_force(generator: &PileupGeneratorConfig) -> Self {
        Self {
            indel_read_end: IndelReadEndSetting::from_environment(),
            mate_overlap: MateOverlapRule::from_env(),
            shift_check_prior_phred: crate::read::shift_check::shift_prior_phred(),
            shift_check_reach_bp: crate::read::shift_check::max_shift(),
            shift_check_min_moved_bp: crate::read::shift_check::min_shifted_span(),
            clip_mismatches: crate::read::misplacement::clip_mismatch_in_force(),
            reference_at_homozygous_variants: ReadStray::from_environment()
                .reference_at_homozygous_variants(),
            clipped_snp_evidence: generator.clipped_snp_rule.map(|rule| ClippedSnpEvidence {
                needs_reference_read: rule.needs_reference_read,
                min_matching_bases: rule.min_matching_bases,
                five_prime_only: rule.five_prime_only,
            }),
            partial_read_rescore_min_indel_bp: generator.clipped_partials_min_indel_len,
            own_variant_positions: crate::locus_generation::pileup::own_variant_positions_listed(),
        }
    }

    /// **The settings as psp-header parameters**, one key a setting, every key every time.
    ///
    /// A setting that is off is the string `"off"`, and so are the two conditions of the
    /// clipped-base rule when the rule is off: the key is still there, so that "off" in one file
    /// and a number in another reads as a difference between two recorded values.
    #[must_use]
    pub(crate) fn parameters(&self) -> Vec<(String, ParameterValue)> {
        // Exhaustive, so a setting added to the struct fails to compile here and cannot go
        // unrecorded.
        let Self {
            indel_read_end,
            mate_overlap,
            shift_check_prior_phred,
            shift_check_reach_bp,
            shift_check_min_moved_bp,
            clip_mismatches,
            reference_at_homozygous_variants,
            clipped_snp_evidence,
            partial_read_rescore_min_indel_bp,
            own_variant_positions,
        } = *self;

        let text = |value: &str| ParameterValue::String(value.to_owned());
        let off = || text(OFF);
        // A count is written as a number while it fits TOML's signed integer, and as its own
        // digits past that, which no real run reaches: a writer must not build a header its own
        // reader refuses.
        let count = |value: u64| match i64::try_from(value) {
            Ok(value) => ParameterValue::Integer(value),
            Err(_) => ParameterValue::String(value.to_string()),
        };

        let (clipped, clipped_min_matching, clipped_ends) = match clipped_snp_evidence {
            None => (off(), off(), off()),
            Some(ClippedSnpEvidence {
                needs_reference_read,
                min_matching_bases,
                five_prime_only,
            }) => (
                text(if needs_reference_read { "on" } else { "capped" }),
                count(min_matching_bases as u64),
                text(if five_prime_only { "five" } else { "both" }),
            ),
        };

        [
            ("indel-read-end", text(indel_read_end.spelled())),
            ("mate-overlap", text(mate_overlap.spelled())),
            (
                "shift-check-prior-phred",
                match shift_check_prior_phred {
                    Some(prior) => ParameterValue::Float(prior),
                    None => off(),
                },
            ),
            (
                "shift-check-reach-bp",
                ParameterValue::Integer(shift_check_reach_bp),
            ),
            (
                "shift-check-min-moved-bp",
                count(shift_check_min_moved_bp as u64),
            ),
            ("clip-mismatches", text(clip_mismatches)),
            (
                "reference-at-homozygous-variants",
                ParameterValue::Boolean(reference_at_homozygous_variants),
            ),
            ("clipped-snp-evidence", clipped),
            ("clipped-snp-min-matching-bases", clipped_min_matching),
            ("clipped-snp-ends", clipped_ends),
            (
                "partial-read-rescore-min-indel-bp",
                match partial_read_rescore_min_indel_bp {
                    Some(length) => ParameterValue::Integer(i64::from(length)),
                    None => off(),
                },
            ),
            (
                "own-variant-positions",
                match own_variant_positions {
                    Some(positions) => count(positions as u64),
                    None => off(),
                },
            ),
        ]
        .into_iter()
        .map(|(setting, value)| {
            (
                format!("{READ_PREPARATION_PROVENANCE_PREFIX}{setting}"),
                value,
            )
        })
        .collect()
    }
}

/// **The one setting calling acts on as well**: the read-end rule's second half, the re-read of
/// a spelling one base apart, runs at calling and takes its setting from the calling run's own
/// environment (`run::records`), not from the files.
const READ_AGAIN_AT_CALLING: &str = "read-preparation-indel-read-end";

/// How many files a line names before it gives the rest as a count: a cohort is one sample to
/// several thousand, and a line naming them all would not be read.
const FILES_NAMED_IN_A_LINE: usize = 5;

/// How a value that a file does not hold is given.
const NOT_RECORDED: &str = "not recorded";

/// **What a calling run says about how its psp files were written**: lines for the log alone,
/// notes for the log and the terminal, and warnings, which reach the terminal of a quiet run
/// too.
#[derive(Debug, Default, PartialEq, Eq)]
pub struct WhatThePspFilesRecord {
    /// The build that wrote the files and the settings they agree on, one line each. For the
    /// log and not the terminal: fourteen lines that say the same on every run of one cohort.
    pub lines: Vec<String>,
    /// One for each setting the files agree on and this pvc would write otherwise: files
    /// written under an earlier default, which are called as they are.
    pub notes: Vec<String>,
    /// One for each thing a person should not find out later: files that record no settings, a
    /// setting the files disagree on, a setting calling reads again with another value.
    pub warnings: Vec<String>,
}

/// **Read the record back from a cohort's headers and say what it holds.**
///
/// `files` are the psp files of one run, each with the path it was opened from, in the run's
/// sample order. `in_force` is what this process would write
/// (`ReadPreparation::parameters`).
///
/// It reports and never refuses, as the run report does for read filters. Three cases get a
/// warning:
///
/// - **files that record no setting at all**, written before 2026-12-24. They are named once,
///   as "settings not recorded", and left out of the comparison of single settings, which
///   would otherwise repeat the same files twelve times;
/// - **a setting the other files do not agree on**, with each value and the files that hold it;
/// - **the read-end rule recorded with a value other than this run's**, because calling applies
///   the rule's second half by its own environment.
///
/// A setting on which the files agree is a line of the log. Where this pvc would write another
/// value it is a note as well: files written under an earlier default are called as they are,
/// and the run says so without a warning.
#[must_use]
pub fn what_the_psp_files_record<'a>(
    files: impl IntoIterator<Item = (&'a Path, &'a Header)>,
    in_force: &[(String, ParameterValue)],
) -> WhatThePspFilesRecord {
    let files: Vec<(&Path, &Header)> = files.into_iter().collect();
    let mut said = WhatThePspFilesRecord::default();
    builds_of(&files, &mut said);

    let records_settings = |header: &Header| {
        header
            .writer
            .parameters
            .keys()
            .any(|key| key.starts_with(READ_PREPARATION_PROVENANCE_PREFIX))
    };
    let (recording, silent): (Vec<_>, Vec<_>) = files
        .iter()
        .copied()
        .partition(|(_, header)| records_settings(header));
    if !silent.is_empty() {
        let its_reads = "the settings its reads were prepared with";
        let which = match (recording.is_empty(), silent.len()) {
            (true, 1) => format!("the psp file does not record {its_reads}"),
            (true, count) => format!("none of the {count} psp files records {its_reads}"),
            (false, 1) => format!(
                "1 of the {} psp files does not record {its_reads}",
                files.len()
            ),
            (false, count) => format!(
                "{count} of the {} psp files do not record the settings their reads were \
                 prepared with",
                files.len()
            ),
        };
        said.warnings.push(format!(
            "{which} (settings {NOT_RECORDED}): {}. \
             Such a file was written before 2026-12-24, and nothing in it says which shift-check \
             reach, read-end rule or other read-preparation setting was in force",
            named(silent.iter().map(|(path, _)| *path))
        ));
    }
    if recording.is_empty() {
        return said;
    }

    // **Keys from every file, not from this build's list**, so a setting another build
    // recorded and this one does not know is compared too.
    let mut settings: Vec<&str> = recording
        .iter()
        .flat_map(|(_, header)| header.writer.parameters.keys())
        .filter(|key| key.starts_with(READ_PREPARATION_PROVENANCE_PREFIX))
        .map(String::as_str)
        .collect();
    settings.sort_unstable();
    settings.dedup();

    let mut agreed: Vec<String> = Vec::new();
    for setting in settings {
        // Each value with the files that hold it, in the order the files were given.
        let mut values: Vec<(String, Vec<&Path>)> = Vec::new();
        for (path, header) in &recording {
            let value = header
                .writer
                .parameters
                .get(setting)
                .map_or_else(|| NOT_RECORDED.to_owned(), as_the_header_spells_it);
            match values.iter_mut().find(|(seen, _)| *seen == value) {
                Some((_, holders)) => holders.push(path),
                None => values.push((value, vec![path])),
            }
        }
        let this_run = in_force
            .iter()
            .find(|(key, _)| key == setting)
            .map(|(_, value)| as_the_header_spells_it(value));

        if let [(value, _)] = values.as_slice() {
            agreed.push(match &this_run {
                Some(now) if now != value => {
                    said.notes.push(format!(
                        "the psp files were written with {setting} = {value}, and this pvc \
                         would write {now}; they are called as they are"
                    ));
                    format!("  {setting} = {value} (this pvc would write {now})")
                }
                Some(_) => format!("  {setting} = {value}"),
                None => format!("  {setting} = {value} (a setting this pvc does not have)"),
            });
        } else {
            said.warnings.push(format!(
                "the psp files were not prepared alike: {setting} is {}. Nothing refuses this, \
                 and these samples are called together on reads prepared differently",
                values
                    .iter()
                    .map(|(value, holders)| format!(
                        "{value} in {}",
                        named(holders.iter().copied())
                    ))
                    .collect::<Vec<_>>()
                    .join("; ")
            ));
        }

        if setting == READ_AGAIN_AT_CALLING
            && let Some(now) = &this_run
        {
            for (value, holders) in &values {
                if value == now || value == NOT_RECORDED {
                    continue;
                }
                said.warnings.push(format!(
                    "{setting} is {value} in {} and {now} in this run (PVC_INDEL_READ_END). The \
                     read-end rule acts twice, on the reads as they are collected and again at \
                     calling, and calling takes its setting from this run: for those files the \
                     two halves do not match",
                    named(holders.iter().copied())
                ));
            }
        }
    }
    if !agreed.is_empty() {
        let whose = if silent.is_empty() && recording.len() == files.len() {
            match files.len() {
                1 => "the psp file".to_owned(),
                count => format!("all {count} psp files"),
            }
        } else {
            match recording.len() {
                1 => "the one psp file that records them".to_owned(),
                count => format!("the {count} psp files that record them"),
            }
        };
        said.lines
            .push(format!("read-preparation settings recorded in {whose}:"));
        said.lines.extend(agreed);
    }
    said
}

/// The line, or lines, naming the build that wrote the files.
fn builds_of(files: &[(&Path, &Header)], said: &mut WhatThePspFilesRecord) {
    let mut builds: Vec<(&str, Vec<&Path>)> = Vec::new();
    for (path, header) in files {
        let build = header.writer.commit.as_deref().unwrap_or(NOT_RECORDED);
        match builds.iter_mut().find(|(seen, _)| *seen == build) {
            Some((_, holders)) => holders.push(path),
            None => builds.push((build, vec![path])),
        }
    }
    match builds.as_slice() {
        [] => {}
        [(NOT_RECORDED, _)] => said.lines.push(format!(
            "build that wrote the psp files: {NOT_RECORDED} (written before 2026-12-24)"
        )),
        [(build, _)] => said
            .lines
            .push(format!("build that wrote the psp files: commit {build}")),
        several => {
            said.lines.push(format!(
                "the psp files were written by {} builds:",
                several.len()
            ));
            said.lines
                .extend(several.iter().map(|(build, holders)| match *build {
                    NOT_RECORDED => {
                        format!("  {NOT_RECORDED}: {}", named(holders.iter().copied()))
                    }
                    commit => format!("  commit {commit}: {}", named(holders.iter().copied())),
                }));
        }
    }
}

/// Files by name, the first [`FILES_NAMED_IN_A_LINE`] of them and then how many more.
fn named<'a>(files: impl Iterator<Item = &'a Path>) -> String {
    let files: Vec<&Path> = files.collect();
    let shown: Vec<String> = files
        .iter()
        .take(FILES_NAMED_IN_A_LINE)
        .map(|path| path.display().to_string())
        .collect();
    match files.len() - shown.len() {
        0 => shown.join(", "),
        more => format!("{} and {more} more", shown.join(", ")),
    }
}

/// A recorded value as the header's own text shows it, a string without its quotation marks.
fn as_the_header_spells_it(value: &ParameterValue) -> String {
    match value {
        ParameterValue::Integer(number) => number.to_string(),
        ParameterValue::Float(number) => number.to_string(),
        ParameterValue::Boolean(flag) => flag.to_string(),
        ParameterValue::String(text) => text.clone(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;
    use std::path::PathBuf;

    /// A header that records `settings` and was written by the build `commit`.
    fn header_recording(settings: Option<&ReadPreparation>, commit: Option<&str>) -> Header {
        let mut header = crate::psp::header::a_written_header_for_tests();
        header.writer.commit = commit.map(str::to_owned);
        if let Some(settings) = settings {
            header.writer.record_parameters(settings.parameters());
        }
        header
    }

    /// What is said of `files`, by a run whose own settings are [`unusual`].
    fn said_of(files: &[(&str, &Header)]) -> WhatThePspFilesRecord {
        let paths: Vec<PathBuf> = files.iter().map(|(name, _)| PathBuf::from(name)).collect();
        what_the_psp_files_record(
            paths
                .iter()
                .map(PathBuf::as_path)
                .zip(files.iter().map(|(_, header)| *header)),
            &unusual().parameters(),
        )
    }

    /// Files that agree, written by one build, under this run's own settings: the build and the
    /// twelve settings are listed, and nothing is warned of.
    #[test]
    fn files_that_agree_are_listed_and_nothing_is_warned_of() {
        let header = header_recording(Some(&unusual()), Some("abc123"));
        let said = said_of(&[("a.psp", &header), ("b.psp", &header)]);

        assert_eq!(said.warnings, Vec::<String>::new());
        assert_eq!(said.notes, Vec::<String>::new());
        assert_eq!(
            said.lines[0],
            "build that wrote the psp files: commit abc123"
        );
        assert_eq!(
            said.lines[1],
            "read-preparation settings recorded in all 2 psp files:"
        );
        assert_eq!(said.lines.len(), 2 + 12, "{:#?}", said.lines);
        assert!(
            said.lines
                .contains(&"  read-preparation-shift-check-reach-bp = 61".to_owned()),
            "{:#?}",
            said.lines
        );
        assert!(
            said.lines
                .contains(&"  read-preparation-shift-check-prior-phred = 42.5".to_owned()),
            "{:#?}",
            said.lines
        );
    }

    /// **Two files written with different reaches are warned of, by the setting and by file.**
    /// The case of a cohort assembled from files written before and after 2026-12-23.
    #[test]
    fn a_setting_the_files_disagree_on_is_warned_of_by_name_and_by_file() {
        let new = header_recording(Some(&unusual()), Some("abc123"));
        let old = header_recording(
            Some(&ReadPreparation {
                shift_check_reach_bp: 60,
                ..unusual()
            }),
            Some("abc123"),
        );
        let said = said_of(&[("a.psp", &new), ("b.psp", &old), ("c.psp", &new)]);

        assert_eq!(said.warnings.len(), 1, "{:#?}", said.warnings);
        let warning = &said.warnings[0];
        assert!(
            warning.contains(
                "read-preparation-shift-check-reach-bp is 61 in a.psp, c.psp; 60 in b.psp"
            ),
            "{warning}"
        );
        // The eleven settings they agree on are still listed, and the one they do not is not.
        assert_eq!(said.lines.len(), 2 + 11, "{:#?}", said.lines);
        assert!(
            !said
                .lines
                .iter()
                .any(|line| line.contains("shift-check-reach-bp")),
            "{:#?}",
            said.lines
        );
    }

    /// **A psp written before the record existed is reported as "settings not recorded"**, and
    /// so is its build. Nothing is listed, because nothing is known.
    #[test]
    fn files_without_the_record_are_reported_as_settings_not_recorded() {
        let old = header_recording(None, None);
        let said = said_of(&[("a.psp", &old), ("b.psp", &old)]);

        assert_eq!(
            said.lines,
            vec![
                "build that wrote the psp files: not recorded (written before 2026-12-24)"
                    .to_owned()
            ]
        );
        assert_eq!(said.warnings.len(), 1, "{:#?}", said.warnings);
        assert!(
            said.warnings[0].starts_with(
                "none of the 2 psp files records the settings its reads were prepared with \
                 (settings not recorded): a.psp, b.psp."
            ),
            "{}",
            said.warnings[0]
        );
    }

    /// **Old and new files in one cohort**: the old ones are named once, not once a setting,
    /// and the new ones' settings are listed as theirs. The two builds are told apart.
    #[test]
    fn a_cohort_of_old_and_new_files_names_the_old_ones_once() {
        let old = header_recording(None, None);
        let new = header_recording(Some(&unusual()), Some("abc123"));
        let said = said_of(&[("old.psp", &old), ("new.psp", &new)]);

        assert_eq!(said.warnings.len(), 1, "{:#?}", said.warnings);
        assert!(
            said.warnings[0].starts_with(
                "1 of the 2 psp files does not record the settings its reads were prepared \
                 with (settings not recorded): old.psp."
            ),
            "{}",
            said.warnings[0]
        );
        assert_eq!(
            &said.lines[..4],
            [
                "the psp files were written by 2 builds:",
                "  not recorded: old.psp",
                "  commit abc123: new.psp",
                "read-preparation settings recorded in the one psp file that records them:",
            ]
        );
    }

    /// Files that agree with each other and not with this run are called without a warning,
    /// and the line says what this pvc would write: an older file under a newer default.
    #[test]
    fn files_under_an_earlier_default_are_listed_with_what_this_pvc_would_write() {
        let old = header_recording(
            Some(&ReadPreparation {
                shift_check_reach_bp: 60,
                ..unusual()
            }),
            Some("abc123"),
        );
        let said = said_of(&[("a.psp", &old)]);

        assert_eq!(said.warnings, Vec::<String>::new());
        assert!(
            said.lines.contains(
                &"  read-preparation-shift-check-reach-bp = 60 (this pvc would write 61)"
                    .to_owned()
            ),
            "{:#?}",
            said.lines
        );
        assert_eq!(
            said.notes,
            vec![
                "the psp files were written with read-preparation-shift-check-reach-bp = 60, \
                 and this pvc would write 61; they are called as they are"
                    .to_owned()
            ]
        );
    }

    /// **The read-end rule recorded with another value than this run's is a warning**, even
    /// where every file agrees, because calling applies the rule's second half by the run's own
    /// environment (review `read_level_indel_rule_2026-12-23.md`, finding 3).
    #[test]
    fn the_read_end_rule_under_another_value_than_this_runs_is_warned_of() {
        let one_base = header_recording(
            Some(&ReadPreparation {
                indel_read_end: IndelReadEndSetting::OneBaseAtCalling,
                ..unusual()
            }),
            Some("abc123"),
        );
        let said = said_of(&[("a.psp", &one_base)]);

        assert_eq!(said.warnings.len(), 1, "{:#?}", said.warnings);
        assert!(
            said.warnings[0].starts_with(
                "read-preparation-indel-read-end is one-base in a.psp and reads-only in this run"
            ),
            "{}",
            said.warnings[0]
        );
    }

    /// A line names five files and counts the rest: a cohort may hold thousands.
    #[test]
    fn a_long_list_of_files_is_cut_to_five_names_and_a_count() {
        let old = header_recording(None, None);
        let names: Vec<String> = (0..1_000).map(|index| format!("s{index}.psp")).collect();
        let files: Vec<(&str, &Header)> = names.iter().map(|name| (name.as_str(), &old)).collect();
        let said = said_of(&files);

        assert!(
            said.warnings[0].contains(": s0.psp, s1.psp, s2.psp, s3.psp, s4.psp and 995 more. "),
            "{}",
            said.warnings[0]
        );
    }

    /// A setting a later build recorded and this one does not know is still compared.
    #[test]
    fn a_setting_this_build_does_not_know_is_still_compared() {
        let plain = header_recording(Some(&unusual()), Some("abc123"));
        let mut later = plain.clone();
        later.writer.record_parameters([(
            "read-preparation-a-later-rule".to_owned(),
            ParameterValue::Integer(7),
        )]);
        let said = said_of(&[("a.psp", &plain), ("b.psp", &later)]);

        assert_eq!(said.warnings.len(), 1, "{:#?}", said.warnings);
        assert!(
            said.warnings[0]
                .contains("read-preparation-a-later-rule is not recorded in a.psp; 7 in b.psp"),
            "{}",
            said.warnings[0]
        );
    }

    /// A set of settings in which nothing is at its default and no two values are equal, so a
    /// value written under another setting's key cannot pass.
    fn unusual() -> ReadPreparation {
        ReadPreparation {
            indel_read_end: IndelReadEndSetting::ReadsOnly,
            mate_overlap: MateOverlapRule::SummedPair,
            shift_check_prior_phred: Some(42.5),
            shift_check_reach_bp: 61,
            shift_check_min_moved_bp: 9,
            clip_mismatches: "confirmed",
            reference_at_homozygous_variants: false,
            clipped_snp_evidence: Some(ClippedSnpEvidence {
                needs_reference_read: false,
                min_matching_bases: 3,
                five_prime_only: true,
            }),
            partial_read_rescore_min_indel_bp: Some(21),
            own_variant_positions: Some(1_234),
        }
    }

    fn written(settings: &ReadPreparation) -> BTreeMap<String, ParameterValue> {
        settings.parameters().into_iter().collect()
    }

    /// Every setting lands under its own key with its own value.
    #[test]
    fn every_setting_is_written_under_its_own_key() {
        let text = |value: &str| ParameterValue::String(value.to_owned());
        let expected: BTreeMap<String, ParameterValue> = [
            ("read-preparation-indel-read-end", text("reads-only")),
            ("read-preparation-mate-overlap", text("sum")),
            (
                "read-preparation-shift-check-prior-phred",
                ParameterValue::Float(42.5),
            ),
            (
                "read-preparation-shift-check-reach-bp",
                ParameterValue::Integer(61),
            ),
            (
                "read-preparation-shift-check-min-moved-bp",
                ParameterValue::Integer(9),
            ),
            ("read-preparation-clip-mismatches", text("confirmed")),
            (
                "read-preparation-reference-at-homozygous-variants",
                ParameterValue::Boolean(false),
            ),
            ("read-preparation-clipped-snp-evidence", text("capped")),
            (
                "read-preparation-clipped-snp-min-matching-bases",
                ParameterValue::Integer(3),
            ),
            ("read-preparation-clipped-snp-ends", text("five")),
            (
                "read-preparation-partial-read-rescore-min-indel-bp",
                ParameterValue::Integer(21),
            ),
            (
                "read-preparation-own-variant-positions",
                ParameterValue::Integer(1_234),
            ),
        ]
        .into_iter()
        .map(|(key, value)| (key.to_owned(), value))
        .collect();

        assert_eq!(written(&unusual()), expected);
    }

    /// A setting that is off is written as `off` under its key, and the key list is the same
    /// whatever is off: an absent key would read as a file that does not record the setting.
    #[test]
    fn a_setting_that_is_off_keeps_its_key() {
        let all_off = ReadPreparation {
            indel_read_end: IndelReadEndSetting::Off,
            shift_check_prior_phred: None,
            clip_mismatches: "off",
            clipped_snp_evidence: None,
            partial_read_rescore_min_indel_bp: None,
            own_variant_positions: None,
            ..unusual()
        };
        let entries = written(&all_off);
        for key in [
            "read-preparation-indel-read-end",
            "read-preparation-shift-check-prior-phred",
            "read-preparation-clip-mismatches",
            "read-preparation-clipped-snp-evidence",
            "read-preparation-clipped-snp-min-matching-bases",
            "read-preparation-clipped-snp-ends",
            "read-preparation-partial-read-rescore-min-indel-bp",
            "read-preparation-own-variant-positions",
        ] {
            assert_eq!(
                entries.get(key),
                Some(&ParameterValue::String("off".to_owned())),
                "{key}"
            );
        }
        assert_eq!(
            entries.keys().collect::<Vec<_>>(),
            written(&unusual()).keys().collect::<Vec<_>>(),
        );
    }

    /// The published list is what is written, and every key of it carries the prefix a reader
    /// picks the family out by.
    #[test]
    fn the_published_keys_are_the_keys_written_and_carry_the_prefix() {
        let entries = written(&unusual());
        let mut published: Vec<&str> = READ_PREPARATION_PROVENANCE_KEYS.to_vec();
        published.sort_unstable();
        assert_eq!(
            entries.keys().map(String::as_str).collect::<Vec<_>>(),
            published
        );
        for key in READ_PREPARATION_PROVENANCE_KEYS {
            assert!(key.starts_with(READ_PREPARATION_PROVENANCE_PREFIX), "{key}");
        }
    }

    /// **What this process would write is what its switches' own accessors answer**, and with
    /// the clipped-base rule on, its three keys describe the rule the generator holds. The
    /// values are not pinned: they follow the defaults, and the environment the tests run in.
    #[test]
    fn the_settings_in_force_are_the_ones_the_walk_reads() {
        let generator = PileupGeneratorConfig::default();
        let in_force = ReadPreparation::in_force(&generator);

        assert_eq!(
            in_force.shift_check_reach_bp,
            crate::read::shift_check::max_shift()
        );
        assert_eq!(
            in_force.shift_check_min_moved_bp,
            crate::read::shift_check::min_shifted_span()
        );
        assert_eq!(
            in_force.indel_read_end.rereads_ends_in_the_stream(),
            crate::read::indel_read_end::in_force_from_environment()
        );
        assert_eq!(
            in_force.clipped_snp_evidence.is_some(),
            generator.clipped_snp_rule.is_some()
        );
        assert_eq!(
            in_force.partial_read_rescore_min_indel_bp,
            generator.clipped_partials_min_indel_len
        );
        assert_eq!(in_force.parameters().len(), 12);
    }
}
